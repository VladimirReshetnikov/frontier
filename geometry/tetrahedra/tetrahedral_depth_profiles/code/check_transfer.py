#!/usr/bin/env python3
"""Exact scalar transfer and decimal enclosures for the depth-profile paper.

All proof decisions use integers and fractions. Decimal arithmetic is used
only to display the results after their rational comparisons have passed.
"""
from fractions import Fraction as F
from decimal import Decimal, localcontext
from math import isqrt
import argparse
import json
from pathlib import Path


def ceil_cuberoot_fraction(value):
    lo, hi = 0, 1
    while hi**3 * value.denominator < value.numerator:
        hi *= 2
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if mid**3 * value.denominator >= value.numerator:
            hi = mid
        else:
            lo = mid
    return hi


def dec(value, digits=60):
    with localcontext() as context:
        context.prec = digits
        return str(Decimal(value.numerator) / Decimal(value.denominator))


def encode(value):
    return {"exact": str(value), "decimal": dec(value)}


def verify(theta0=F(41, 25), e=F(86, 1250), D0=F(529, 256)):
    Gamma = 2 + e
    kappa = D0 / Gamma
    theta = F(2, 3) + (theta0 - F(2, 3)) / kappa
    scale = 10**6
    R = F(ceil_cuberoot_fraction(27 * theta * scale**3), scale)
    radicand = 16 * theta * scale**2
    hs = isqrt(radicand.numerator // radicand.denominator)
    if hs**2 < radicand:
        hs += 1
    G = F(hs, scale) - 3
    R0 = F(ceil_cuberoot_fraction(27 * theta0 * 10**12), 10**4)
    margins = {
        "authorized_depth_above_normalized_depth": Gamma - D0,
        "R_cube": R**3 - 27 * theta,
        "G_square": (G + 3)**2 - 16 * theta,
        "R_above_G": R - G,
        "paired_excursion": theta0 - (F(2, 3) + kappa * (theta - F(2, 3))),
        "row_cap": theta0 - theta * (1 + 2 * kappa) / 3,
        "corner_budget": 27 * theta0 - (kappa * R + (1 - kappa) * G)**3,
        "defect_budget": (R0 - 1 - D0)
            - (kappa**2 * (R - 1) + D0 * (1 - 2 * kappa)),
    }
    assert F(1) < theta0 < theta < 2
    assert margins["paired_excursion"] == 0
    assert all(v > 0 for k, v in margins.items() if k != "paired_excursion")
    cube = F(729) / theta
    with localcontext() as context:
        context.prec = 75
        upper = (Decimal(cube.numerator) / Decimal(cube.denominator)) ** (Decimal(1) / 3)
        lo = F(int(upper * 10**12), 10**12)
        hi = lo + F(1, 10**12)
        old_cube = F(12150000, 27343)
        old = (Decimal(old_cube.numerator) / Decimal(old_cube.denominator)) ** (Decimal(1) / 3)
        comparison = {
            "old_upper_decimal": str(old),
            "new_upper_decimal": str(upper),
            "decrease_decimal": str(old - upper),
            "interval_width_reduction_percent": str(100 * (old - upper) / (old - Decimal("4.5"))),
        }
    assert lo**3 < cube < hi**3
    assert cube < F(12150000, 27343)
    return {
        "status": "PASS",
        "scope": "Scalar transfer only; the depth theorem and complete finite forest are separate dependencies.",
        "parameters": {k: encode(v) for k, v in {
            "theta0": theta0, "theta": theta, "e": e, "D0": D0,
            "Gamma": Gamma, "kappa": kappa, "R0": R0, "R": R, "G": G,
            "upper_endpoint_cubed": cube,
        }.items()},
        "margins": {k: encode(v) for k, v in margins.items()},
        "strictness": "The zero scalar pair margin is sufficient because actual lambda=D0/D_original is strictly below kappa.",
        "certified_upper_endpoint_interval": [str(lo), str(hi)],
        "decimal_comparison_for_exposition": comparison,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--theta0", default="41/25")
    parser.add_argument("--e", default="86/1250")
    parser.add_argument("--D0", default="529/256")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = verify(F(args.theta0), F(args.e), F(args.D0))
    rendered = json.dumps(result, indent=2) + "\n"
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(rendered)
    print(rendered)

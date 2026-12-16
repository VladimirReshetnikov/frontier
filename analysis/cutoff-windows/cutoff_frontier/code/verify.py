#!/usr/bin/env python3
"""Finite checks supporting cutoff_frontier.tex.

The infinite construction and asymptotic quantifiers are proved in the paper.
This script checks finite identities and constants, not the full theorem.
The default run needs Python's standard library only.
With --numeric it additionally uses mpmath for numerical diagnostics.
"""
from __future__ import annotations
import argparse
import json
import math
from fractions import Fraction as Q
from pathlib import Path


def plateau_coefficients(n: int) -> dict[int, int]:
    """Coefficients of w^n sum_{k=0}^n C(n+k-1,k)(1-w)^k."""
    out: dict[int, int] = {}
    for k in range(n + 1):
        for j in range(k + 1):
            out[n + j] = out.get(n + j, 0) + (
                math.comb(n + k - 1, k) * math.comb(k, j) * (-1) ** j
            )
    return {k: v for k, v in out.items() if v}


def falling(n: int, j: int) -> int:
    return math.prod(range(n - j + 1, n + 1))


def exact_checks(max_n: int = 64) -> dict:
    count = 0
    for n in range(1, max_n + 1):
        c = plateau_coefficients(n)
        assert all(n <= k <= 2 * n for k in c)
        assert sum(c.values()) == 1
        assert Q(sum(abs(x) for x in c.values())) <= Q(4, 3) * 8 ** n
        # Exact order n+1 contact with the constant at w=1.
        for j in range(1, n + 1):
            assert sum(v * falling(k, j) for k, v in c.items()) == 0
            count += 1
        remainder_majorant = Q(2 ** n) * Q(1, 4) ** (n + 1) / Q(3, 4)
        assert remainder_majorant == Q(1, 3 * 2 ** n)
        assert remainder_majorant <= Q(1, 6)
        future = Q(8, 3) * Q(1, 2) ** (4 * n + 6)
        assert future == Q(1, 24) * Q(1, 16) ** n
    assert 1 - Q(1, 12288) > Q(9, 10)
    assert Q(5, 6) * Q(9, 10) == Q(3, 4)
    assert Q(3, 4) - Q(1, 16) - Q(1, 24) == Q(31, 48)
    assert Q(31, 48) > Q(1, 2)
    return {
        "status": "PASS",
        "polynomials_checked": max_n,
        "exact_flat_jet_identities": count,
        "gluing_margin": "31/48",
        "future_tail_factor": "1/24",
        "near_origin_envelope_lower_bound": "12287/12288",
        "method": "integer and rational arithmetic",
    }


def numerical_checks() -> dict:
    import mpmath as mp
    mp.mp.dps = 90
    worst = mp.mpf(0)
    for j in range(1, 1000):
        delta = mp.mpf(j) / 1000
        assert delta - mp.log1p(delta) >= delta ** 2 / 4
        assert -delta - mp.log1p(-delta) >= delta ** 2 / 2
    # One independent integral check of the Gamma moment for exp(i omega t).
    T, L, r, omega = map(mp.mpf, [64, 32, 1, 2])
    k = int(mp.floor(r * T * T / L))
    h = k / T
    sd = mp.sqrt(k) / h
    def density(t):
        if t == 0:
            return mp.mpf(0)
        return mp.exp(k * mp.log(h) - mp.loggamma(k)
                      + (k - 1) * mp.log(t) - h * t)
    cuts = [mp.mpf(0), T-8*sd, T-4*sd, T, T+4*sd, T+8*sd, mp.inf]
    integral = mp.quad(lambda t: density(t) * mp.exp(1j*omega*t), cuts)
    closed = (h / (h - 1j * omega)) ** k
    moment_error = abs(integral - closed)
    assert moment_error < mp.mpf("1e-65")
    # Gamma circle geometry and tail-bound rounding on a deterministic grid.
    for rr in [mp.mpf(".2"), mp.mpf(1), mp.mpf(3)]:
        for TT in [mp.mpf(100), mp.mpf(1000)]:
            for frac in [mp.mpf(".2"), mp.mpf(".5"), mp.mpf(1)]:
                LL = TT * frac
                kk = int(mp.floor(rr * TT ** 2 / LL))
                hh = kk / TT
                radius = mp.sqrt(hh ** 2 + rr ** 2 / 4)
                ratio = (hh / radius) ** (kk-1)
                assert ratio <= mp.exp(-rr * LL / 32)
                for j in range(120):
                    z = hh + radius * mp.exp(2j * mp.pi * j / 120)
                    identity_error = abs(abs(z)**2 - 2*hh*z.real - rr**2/4)
                    worst = max(worst, identity_error)
                    if z.real <= 0:
                        assert abs(z) <= rr/2 + mp.mpf("1e-80")
    return {
        "status": "PASS",
        "precision_decimal_digits": mp.mp.dps,
        "gamma_shape": k,
        "gamma_rate": str(h),
        "gamma_moment_absolute_error": mp.nstr(moment_error, 8),
        "max_circle_identity_roundoff": mp.nstr(worst, 8),
        "chernoff_grid_points": 999,
        "method": "numerical diagnostics, not interval certificates",
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--numeric", action="store_true")
    ap.add_argument("--output", type=Path)
    args = ap.parse_args()
    result = {"exact": exact_checks()}
    if args.numeric:
        result["numerical"] = numerical_checks()
    result["scope"] = (
        "Finite algebra and numerical checks only. Complete infinite-series, "
        "analytic-continuation, and universal-schedule proofs are in the paper."
    )
    data = json.dumps(result, indent=2) + "\n"
    if args.output:
        args.output.write_text(data)
    print(data, end="")


if __name__ == "__main__":
    main()

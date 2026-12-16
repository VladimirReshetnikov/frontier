#!/usr/bin/env python3
"""Exact arithmetic audit of the analytic transfer; no floating proof tests.

Usage: python3 check_analytic_transfer.py [--output result.json]
The transfer invokes the supplied finite contact theorem at theta=81/50;
this script verifies all NEW numerical hypotheses, not that older theorem.
"""
from __future__ import annotations
import argparse
import json
from decimal import Decimal, localcontext
from fractions import Fraction as F
from pathlib import Path


def encoded(q: F) -> dict[str, str]:
    return {"numerator": str(q.numerator), "denominator": str(q.denominator)}


def decimal_value(q: F) -> Decimal:
    return Decimal(q.numerator) / Decimal(q.denominator)


def cube_root(q: F) -> Decimal:
    x = decimal_value(q)
    y = x if x >= 1 else Decimal(1)
    for _ in range(100):
        z = (2*y+x/y**2)/3
        if z == y:
            return z
        y = z
    return y


def audit() -> dict:
    theta0, D0, R0 = F(81,50), F(16939,8192), F(881,250)
    theta1, e = F(16201,10000), F(279,4096)
    kappa, R, G = F(16939,16942), F(7047,2000), F(21,10)
    assert kappa == D0/(2+e)
    A = (1-e)**3
    b = 2*e-F(2,3)*e**2
    c = (F(7,10)-e)**2
    psi = 2*(A+(3*c-b)*F(2,11)*e**2)
    s = (theta1-1)+2*(theta1/(1+(theta1-1)/2)-1)
    M = kappa*R+(1-kappa)*G
    margins = {
        "gap": psi-theta1,
        "pair_transfer": theta0-(1+kappa*(theta1-1)),
        "elementary_transfer": F(2,3)*(1-kappa)-(theta1-theta0),
        "volume_ceiling": R**3-27*theta1,
        "reflected_ceiling": G-(1+s),
        "sharp_reflected_square_margin": (G+3)**2-16*theta1,
        "corner_transfer": 27*theta0-M**3,
        "defect_transfer": R0-R,
        "retained_depth": 2+e-D0,
        "depth_gap_parameter_cap": F(7,100)-e,
        "original_depth_parameter_cap": F(4107,2500)-theta1,
        "budget_order": R-G,
    }
    assert all(v > 0 for v in margins.values())
    assert theta1 > theta0 > 1 and 0 < kappa < 1
    with localcontext() as ctx:
        ctx.prec = 65
        previous = cube_root(F(450))
        new = 9/cube_root(theta1)
        decimals = {
            "previous_upper_endpoint": str(previous),
            "new_upper_endpoint": str(new),
            "endpoint_decrease": str(previous-new),
            "old_interval_width": str(previous-F(9,2).numerator/Decimal(2)),
            "new_interval_width": str(new-Decimal(9)/2),
            "interval_width_decrease_percent": str(100*(previous-new)/(previous-Decimal(9)/2)),
        }
    return {
        "status": "ALL NEW TRANSFER COMPARISONS VERIFIED EXACTLY",
        "scope": "Rational hypotheses for the analytic transfer, not a replay of the supplied finite theorem",
        "dependency": {
            "theorem": "Supplied retained-depth finite contact alternative",
            "threshold": "81/50",
            "total_depth": "16939/8192",
            "volume_ceiling": "881/250",
            "cap_cases": 125,
        },
        "new_constants": {name: encoded(v) for name,v in {
            "theta":theta1, "e":e, "kappa":kappa, "R":R, "G":G,
            "M":M, "Psi(e)":psi,
        }.items()},
        "positive_margins": {k:encoded(v) for k,v in margins.items()},
        "decimal_displays_not_proof_tests": decimals,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    text = json.dumps(audit(),indent=2)+"\n"
    if args.output:
        args.output.write_text(text)
    else:
        print(text,end="")


if __name__ == "__main__":
    main()

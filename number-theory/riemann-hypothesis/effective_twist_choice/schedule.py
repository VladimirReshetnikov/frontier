#!/usr/bin/env python3
"""Exact symbolic schedule for the report's effective twist theorem.

Large powers remain symbolic. This utility is not a good-prime search,
does not generate L-function tables, and does not construct a PRA proof.
"""
from __future__ import annotations

import argparse
import json
import math
from fractions import Fraction


def ceil_fraction(x: Fraction) -> int:
    return -(-x.numerator // x.denominator)


def symbolic_schedule(q: int, a: int, beta: Fraction, height: Fraction) -> dict:
    if q < 8 or q % 8:
        raise ValueError("the reference-compatible modulus must be a positive multiple of 8")
    a %= q
    if math.gcd(a, q) != 1 or a % 8 != 7:
        raise ValueError("the class must be reduced and congruent to 7 modulo 8")
    if beta <= Fraction(1, 2) or height < 0:
        raise ValueError("require beta > 1/2 and height >= 0")
    b = max(2, ceil_fraction(1 / (beta - Fraction(1, 2))))
    h = ceil_fraction(height)
    k = 18 * b
    Ck = 36 * k * (1 + 2 * k) ** 2
    g = 8 + 5 * h * h
    A0 = 12 * Ck * q * q * k
    ell = q ** 4 + q + 2 * A0 + g + 50
    beta0 = Fraction(1, 2) + Fraction(9, k)
    # B = 2^(2q+g+3) (q^2*2^(2ell)+3).
    # As ell>=1, ceil(log2(q^2*2^(2ell)+3))=bit_length(q^2)+2ell.
    r = 2 * q + g + 5 + (q * q).bit_length() + 2 * ell
    tc = r + 542
    anchor = 1024 * (h + 12) ** 2
    outer = 128 * anchor - 1
    multiplier_M = 2048 * (anchor + 1) ** 2 * outer ** 2
    # These are the small integer premises of the paper's symbolic proof.
    assert ell > 2 * A0 and ell >= q and ell >= 5
    assert ell >= g + 50 and ell >= q ** 4 + 40
    assert beta0 <= beta and r >= 8 and tc >= 550
    return {
        "status": "Explicit ordinary-mathematical bound; uniform PRA success proof remains open.",
        "repository_commit": "161683ec208cf08df64e35d3e159e0d74dd7407f",
        "input": {"q": q, "a": a, "beta": str(beta), "H": str(height)},
        "integer_parameters": {
            "b": b, "h": h, "k": k, "C_k": Ck, "g": g,
            "A_0": A0, "ell": ell, "J": h, "anchor": anchor,
            "outer_numerator": outer, "r": r, "certificate_split_stage": tc,
        },
        "beta_0": str(beta0),
        "exact_symbolic_values": {
            "W": f"2^({ell})",
            "T": f"({q}*2^({ell}))^({k})",
            "D": f"{q}^({2*k-1})*2^({2*k*ell})",
            "R": f"{q*q}*2^({2*ell})",
            "B_an": f"2^({2*q+g+1})*({q*q}*2^({2*ell})+3)",
            "B": f"2^({2*q+g+3})*({q*q}*2^({2*ell})+3)",
            "M": f"{multiplier_M}*({q}*D+1)",
            "L_cap": f"{outer+1}*M",
            "certificate_E": "4*B*L_cap",
            "certificate_nx": f"ceil(2*E*({str(2-beta0)}))",
            "certificate_ny": f"max(1,{4*h}*E)",
        },
        "log2_D_upper_bound_integer": 2 * k * (q + ell),
        "finite_count_targets": {
            "prime_supply": f"D <= {4*q*k*(q+ell)}*prime_count",
            "marked_count": f"W*marked_count <= {3*q*Ck}*D",
            "strict_dominance": "W > 12*C_k*q^2*k*(q+ell)",
        },
        "calculation_scope": "No giant power was evaluated and no prime was selected.",
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--q", type=int, required=True)
    parser.add_argument("--a", type=int, required=True)
    parser.add_argument("--beta", type=Fraction, required=True, help="exact rational, for example 3/4")
    parser.add_argument("--height", type=Fraction, required=True)
    args = parser.parse_args()
    try:
        result = symbolic_schedule(args.q, args.a, args.beta, args.height)
    except ValueError as error:
        parser.error(str(error))
    print(json.dumps(result, indent=2, ensure_ascii=True))


if __name__ == "__main__":
    main()

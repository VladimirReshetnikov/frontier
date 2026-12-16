#!/usr/bin/env python3
"""Exact checks for the joint nilpotent/forcing coefficient formula.

The main comparison computes coefficients recursively from the defining
equation and compares them with the closed Catalan formula. This is a finite
consistency certificate, not a substitute for the proof in the paper.
Requires SymPy; writes inverse_jet_check.json beside this script.
"""
from __future__ import annotations

import json
from math import comb
from pathlib import Path

import sympy as sp


def catalan(n: int) -> int:
    return comb(2 * n, n) // (n + 1)


def scalar_check(max_constant_degree: int = 6, max_forcing_degree: int = 6):
    t = sp.Symbol("t")
    D = 1 - t
    coeff: dict[tuple[int, int], sp.Expr] = {(0, 0): sp.Integer(0)}
    comparisons = 0
    for total in range(1, max_constant_degree + max_forcing_degree + 1):
        for m in range(max_constant_degree + 1):
            r = total - m
            if not 0 <= r <= max_forcing_degree:
                continue
            convolution = sp.Integer(0)
            for j in range(m + 1):
                for k in range(r + 1):
                    if (j, k) in ((0, 0), (m, r)):
                        continue
                    convolution += coeff.get((j, k), 0) * coeff.get((m - j, r - k), 0)
            source = sp.Integer((m, r) == (0, 1)) + t * int((m, r) == (1, 0))
            actual = sp.cancel((source + t * convolution) / D)
            expected = (
                catalan(m + r - 1)
                * comb(m + r, r)
                * t ** (r + 2 * m - 1)
                / D ** (2 * (m + r) - 1)
            )
            assert sp.cancel(actual - expected) == 0, (m, r)
            cleared = sp.cancel(D ** (2 * (m + r) - 1) * actual)
            assert cleared.is_polynomial(t)
            assert sp.degree(cleared, t) == 2 * (m + r) - 1 - r
            coeff[m, r] = actual
            comparisons += 1
    return {
        "constant_degree_max": max_constant_degree,
        "forcing_degree_max": max_forcing_degree,
        "exact_bivariate_coefficient_comparisons": comparisons,
        "method": "Recursive extraction from W=h+t*(epsilon+W+W^2), compared with closed Catalan formula.",
    }


def chain_check(d: int = 3, q: int = 4, forcing_degree: int = 3):
    times = sp.symbols(f"t1:{d + 1}")
    eps, h = sp.symbols("epsilon h")
    P = sp.prod(times)
    forcing_path = sp.prod(times[:-1])
    H = forcing_path * h

    def truncate(expr):
        poly = sp.Poly(sp.expand(expr), eps, h)
        return sp.Add(*(
            c * eps**m * h**r
            for (m, r), c in poly.terms()
            if m < q and r <= forcing_degree
        ))

    first = truncate(sp.Add(*(
        catalan(k - 1) * P ** (k - 1) * (H + eps * P) ** k
        for k in range(1, q + forcing_degree)
    )))
    coordinates = [None] * d
    coordinates[-1] = truncate(h + times[-1] * (eps + first**2))
    for i in range(d - 2, -1, -1):
        coordinates[i] = truncate(times[i] * coordinates[i + 1])
    assert truncate(coordinates[0] - first) == 0

    degree_checks = []
    poly = sp.Poly(first, eps, h)
    for r in range(forcing_degree + 1):
        top = poly.coeff_monomial(eps ** (q - 1) * h**r)
        actual_degree = sp.Poly(top, *times).total_degree()
        expected_degree = d * (2 * (q + r) - 3) - r
        assert actual_degree == expected_degree
        degree_checks.append({"forcing_degree": r, "top_total_time_degree": actual_degree})
    return {
        "dimension": d,
        "nilpotence_index": q,
        "forcing_degree_max": forcing_degree,
        "truncated_system_residual": "zero",
        "sharp_degree_checks": degree_checks,
    }


def main():
    result = {
        "status": "passed",
        "scalar_joint_jets": scalar_check(),
        "acyclic_chain": chain_check(),
        "scope": "Finite exact consistency checks; no proof-assistant verification is claimed.",
    }
    path = Path(__file__).with_name("inverse_jet_check.json")
    path.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()

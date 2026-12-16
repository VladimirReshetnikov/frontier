#!/usr/bin/env python3
"""Exact finite algebra checks for the sharpness construction.

This verifies the polynomial building blocks, not the infinite analytic proof.
All identities and inequalities checked below use integer arithmetic.
"""
from math import comb
import json


def polynomial(n):
    p = [0] * (2 * n + 1)
    for k in range(n + 1):
        for j in range(k + 1):
            p[n + j] += comb(n + k - 1, k) * comb(k, j) * (-1) ** j
    return p


def translate_to_one(p):
    """Coefficients of p(1+w), exactly."""
    return [sum(p[k] * comb(k, j) for k in range(j, len(p))) for j in range(len(p))]


def main():
    records = []
    for n in range(1, 65):
        p = polynomial(n)
        assert all(c == 0 for c in p[:n])
        assert p[n] != 0 and p[2 * n] != 0
        assert sum(p) == 1
        at_one = translate_to_one(p)
        assert at_one[0] == 1 and all(c == 0 for c in at_one[1:n + 1])
        expected = [(-1) ** j * comb(n + j - 1, j) * comb(2 * n, n - j) for j in range(n + 1)]
        assert p[n:] == expected
        l1 = sum(abs(c) for c in p)
        intermediary_bound = sum(comb(n + k - 1, k) * 2 ** k for k in range(n + 1))
        assert l1 <= intermediary_bound < 8 ** n
        # 2 - 1/(25 n) >= 49/25, checked after clearing positive denominators.
        assert 1 <= n and 50 * n - 1 >= 49 * n
        if n <= 8 or n in (16, 32, 64):
            records.append({"n": n, "coefficient_l1": l1, "normalizer": 8 ** n,
                            "zero_at_0_order": n, "P_minus_1_zero_at_1_at_least": n + 1})
    output = {"status": "passed", "checked_n": [1, 64],
              "arithmetic": "integer only",
              "scope": "finite polynomial identities and norm bounds; not a verification of the analytic theorem",
              "records": records}
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()

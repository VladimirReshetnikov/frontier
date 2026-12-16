#!/usr/bin/env python3
"""Exact recurrence-identity checks for the Bell proof repair.

The proof is in the paper. This program uses only the standard library,
and compares both sides of the finite double-sum identity independently.
"""
from fractions import Fraction as Q
from math import factorial
import json


def check():
    count = 0
    for lam in [Q(1, 2), Q(1), Q(3, 2), Q(2), Q(7, 3)]:
        r = [lam / factorial(j) for j in range(14)]
        a = [Q(1)]
        for n in range(13):
            a.append(sum((r[j] * a[n-j] for j in range(n+1)), Q(0)) / (n+1))
        def term(j):
            return a[j] if j >= 0 else Q(0)
        for m in range(1, 12):
            lhs = m * (m+2) * (a[m+1]**2 - a[m]*a[m+2])
            rhs = a[m+1] * (r[0]*a[m] - a[m+1])
            for k in range(m+1):
                for ell in range(k+1, m+1):
                    rhs += (r[k+1]*r[ell]-r[ell+1]*r[k]) * (
                        term(m-ell)*term(m-k-1) - term(m-k)*term(m-ell-1))
            assert lhs == rhs, (lam, m, lhs, rhs)
            if lam >= 1:
                assert lhs > 0
            count += 1
        assert a[1]**2-a[0]*a[2] == lam*(lam-1)/2
    return {"status": "PASS", "identity_checks": count,
            "parameters": ["1/2", "1", "3/2", "2", "7/3"],
            "arithmetic": "exact fractions.Fraction",
            "role": "Finite consistency checks supplementing the proof."}


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O; the checks use assertions.")
    print(json.dumps(check(), indent=2))

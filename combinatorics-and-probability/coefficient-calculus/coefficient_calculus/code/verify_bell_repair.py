#!/usr/bin/env python3
"""Exact rational checks supporting bell_repair.tex.

These finite checks supplement, and do not replace, the proofs in the paper.
Only Python's standard library is needed.
"""

from fractions import Fraction
from math import factorial
import random


def exponential_coefficients(r, degree):
    """[t^n] exp(sum r[j] t^(j+1)/(j+1)), by differentiation."""
    a = [Fraction(1)]
    for n in range(degree):
        a.append(sum(r[j] * a[n-j] for j in range(n+1)) / (n+1))
    return a


def check_hansen_identity():
    # Signed rationals check the identity without using its positivity assumptions.
    rng = random.Random(4819)
    count = 0
    for _ in range(30):
        r = [Fraction(rng.randrange(-4, 8), rng.randrange(1, 6))
             for _ in range(14)]
        a = exponential_coefficients(r, 13)
        for n in range(1, 12):
            lhs = n * (n+2) * (a[n+1]**2 - a[n] * a[n+2])
            rhs = a[n+1] * (r[0] * a[n] - a[n+1])
            for i in range(n+1):
                for j in range(i+1, n+1):
                    a_prev = a[i-1] if i else 0
                    rhs += ((a[i] * a[j-1] - a_prev * a[j])
                            * (r[n-i] * r[n-j+1] - r[n-i+1] * r[n-j]))
            assert lhs == rhs, (n, lhs, rhs)
            count += 1
    return count


def check_touchard_shape():
    count = 0
    for lam in [Fraction(1), Fraction(3, 2), Fraction(2), Fraction(13, 7)]:
        r = [lam / factorial(j) for j in range(65)]
        a = exponential_coefficients(r, 64)
        for n in range(1, 64):
            determinant = a[n]**2 - a[n-1] * a[n+1]
            assert determinant >= 0
            assert (determinant == 0) == (lam == 1 and n == 1)
            # Strict log-convexity of the unnormalized Touchard values.
            b_prev, b, b_next = (a[n-1] * factorial(n-1),
                                 a[n] * factorial(n),
                                 a[n+1] * factorial(n+1))
            assert b_prev * b_next > b*b
            count += 1
    # Counterexamples for the omitted initial hypothesis in the monograph.
    for c in [Fraction(1, 2), Fraction(1, 3), Fraction(7, 8)]:
        a = exponential_coefficients([c] * 3, 2)
        assert a[1]**2 - a[0] * a[2] == c * (c-1) / 2 < 0
    return count


if __name__ == "__main__":
    print(f"Hansen identity: {check_hansen_identity()} exact rational checks passed.")
    print(f"Touchard shape: {check_touchard_shape()} exact rational checks passed.")
    print("Omitted-hypothesis counterexamples: three exact checks passed.")

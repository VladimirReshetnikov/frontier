#!/usr/bin/env python3
"""Exact check using monomial matrices and cyclotomic arithmetic (Python 3.9+)."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import gcd, lcm


def divide_monic(dividend, divisor):
    """Return integral quotient and remainder, coefficients low degree first."""
    a = list(dividend)
    size = len(a) - len(divisor) + 1
    quotient = [0] * max(0, size)
    for i in reversed(range(size)):
        quotient[i] = a[i + len(divisor) - 1]
        for j, b in enumerate(divisor):
            a[i + j] -= quotient[i] * b
    return quotient, a[:len(divisor) - 1]


@lru_cache(None)
def cyclotomic(n):
    coeffs = [-1] + [0] * (n - 1) + [1]
    for d in range(1, n):
        if n % d == 0:
            coeffs, remainder = divide_monic(coeffs, cyclotomic(d))
            assert not any(remainder)
    return tuple(coeffs)


def traces(perm, phase, conductor):
    """All n power sums by literal iteration of the monomial matrix."""
    n = len(perm)
    current = list(range(n))
    total = [0] * n
    values = []
    for _ in range(n):
        counts = [0] * conductor
        for j in range(n):
            total[j] += phase[current[j]]
            current[j] = perm[current[j]]
            if current[j] == j:
                counts[total[j] % conductor] += 1
        _, remainder = divide_monic(counts, cyclotomic(conductor))
        values.append(remainder)
    return values


def first_disagreement(perm, phase_a, phase_b, conductor):
    # Newton identities equate the first unequal power sum and coefficient indices.
    a = traces(perm, phase_a, conductor)
    b = traces(perm, phase_b, conductor)
    return next((k for k, (u, v) in enumerate(zip(a, b), 1) if u != v), None)


def check_weyl(n):
    conductor = lcm(2, n)
    counts = Counter()
    for a, b in product(range(n), repeat=2):
        perm = [(j + b) % n for j in range(n)]
        phase = [conductor // n * a * j for j in range(n)]
        # Scalar c multiplies both spectra by the same phase. All n choices agree
        # on the first discrepancy index. Both values of the external sign are included.
        for sign in range(2):
            phase_b = [p + sign * (conductor // 2) for p in phase]
            actual = first_disagreement(perm, phase, phase_b, conductor)
            r = lcm(n // gcd(a, n), n // gcd(b, n))
            expected = r if sign and r % 2 else None
            assert actual == expected, (n, a, b, sign, actual, expected)
            counts[actual] += n
    total = 2 * n**3
    assert sum(counts.values()) == total
    trace = Fraction(counts[1], total)
    full = Fraction(total - counts[None], total)
    dyadic_part = n & -n
    assert trace == Fraction(1, 2 * n**2)
    assert full == Fraction(1, 2 * dyadic_part**2)
    histogram = {k: counts[k] for k in sorted(k for k in counts if k is not None)}
    print(f"{n:2d}  {total:5d}  {str(trace):>7s}  {str(full):>7s}  {histogram}")


def check_nonsplit():
    # Fiber product of D8 and Q8 over the common Pauli projective quotient C2^2.
    # U = (-1)^c X^b Z^a, V = (-1)^d i^(a+b) X^b Z^a.
    counts = Counter()
    for a, b, c, d in product(range(2), repeat=4):
        perm = [(j + b) % 2 for j in range(2)]
        phase_u = [2 * (c + a * j) for j in range(2)]
        phase_v = [2 * (d + a * j) + a + b for j in range(2)]
        observed = first_disagreement(perm, phase_u, phase_v, 4)
        expected = (1 if c != d else None) if a == b == 0 else (2 if (a + b) % 2 else None)
        assert expected == observed
        counts[observed] += 1
    assert counts == {1: 2, 2: 8, None: 6}
    print("D8 x_(C2^2) Q8: trace 1/8, full 5/8; first index 1: 2, index 2: 8.")


if __name__ == "__main__":
    print(" n  order    trace     full  first-index counts")
    for degree in range(1, 17):
        check_weyl(degree)
    check_nonsplit()

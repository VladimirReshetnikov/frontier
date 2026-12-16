#!/usr/bin/env python3
"""Exact residue-class and distinguishing-prime check for the degree-five pair."""
from collections import Counter
from math import gcd, isqrt

MODULUS = 9240
RADICANDS = (3, -2, 11, -10, 7)
PATTERN = (1, 1, 1, 1, -1)


def jacobi(a, n):
    """Jacobi symbol for positive odd n, using quadratic reciprocity."""
    assert n > 0 and n % 2 == 1
    a %= n
    value = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                value = -value
        if a % 4 == 3 and n % 4 == 3:
            value = -value
        a, n = n % a, a
    return value if n == 1 else 0


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def signature(residue):
    return tuple(jacobi(a, residue) for a in RADICANDS)


def main():
    units = [r for r in range(1, MODULUS) if gcd(r, MODULUS) == 1]
    counts = Counter(signature(r) for r in units)
    assert len(units) == 1920 and len(counts) == 32
    assert set(counts.values()) == {60}
    hits = [p for p in range(3, 1100) if prime(p) and gcd(p, MODULUS) == 1
            and signature(p) == PATTERN]
    # Independent check of the signs using the power test modulo each prime.
    for p in range(3, 1100):
        if prime(p) and gcd(p, MODULUS) == 1:
            assert signature(p) == tuple(
                1 if pow(a, (p - 1) // 2, p) == 1 else -1 for a in RADICANDS)
    assert hits == [491, 659, 1019]
    print("Quartics X^4 - 2X^2 - 2 and X^4 - 2X^2 - 10; twist by sqrt(7).")
    print(f"Modulo {MODULUS}: {len(units)} units, {len(counts)} patterns, "
          f"{counts[PATTERN]} classes per pattern.")
    print("Disagreement density 60/1920 = 1/32. First three unramified primes:", *hits)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Check the three local reflection gadgets exactly. Uses only Python 3."""
from fractions import Fraction as F
from itertools import product


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def check(b, allowed_residues, expected):
    n = len(b)
    h = [[F(i == j) - F(2 * b[i] * b[j], dot(b, b)) for j in range(n)]
         for i in range(n)]
    frequency = [[3 * x for x in row] for row in h]
    assert all(v.denominator == 1 for row in frequency for v in row)
    assert all(dot(row, row) == 3 ** 2 for row in frequency)
    assert all(dot(h[i], h[j]) == (i == j) for i in range(n) for j in range(n))
    minima = {}
    for signs in product((-1, 1), repeat=n):
        residue = abs(dot(b, signs))
        hs = [dot(row, signs) for row in h]
        dist_sq = sum((abs(z) - 1) ** 2 for z in hs)
        assert (dist_sq == 0) == (residue in allowed_residues)
        minima[residue] = min(minima.get(residue, dist_sq), dist_sq)
    assert min(v for r, v in minima.items() if r not in allowed_residues) == expected
    print(f"b = {b}; normalized integer frequency length = 3; {2**n} signs")
    print("  min squared distance by absolute constraint residue:")
    print("  " + ", ".join(f"{r} -> {v}" for r, v in sorted(minima.items())))
    print(f"  minimum over failing signs = {expected}")


if __name__ == "__main__":
    check((1, 1, 1, 1, 1, 1), {0, 6}, F(8, 3))
    check((1, -1, -2), {0}, F(4, 3))
    check((1, 1, -2), {0}, F(4, 3))

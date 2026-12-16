#!/usr/bin/env python3
"""Exact spectra of the conic direct sum and the glued pair, in Gauss-sum units."""

from collections import Counter
from itertools import product
from math import gcd


def character(p):
    squares = {u * u % p for u in range(1, p)}
    return [0] + [1 if u in squares else -1 for u in range(1, p)]


def conic(p):
    return [(1, t, t * t % p) for t in range(p)] + [(0, 0, 1)]


def projection_table(p, dimension, symbol, chi):
    """Expand the signed projective symbol; tabulate its dot-product sums."""
    values = [0] * (p ** dimension)
    for point, sign in symbol.items():
        # The recurrence adds one coordinate at a time and enumerates linear
        # forms in lexicographic order. Only integer arithmetic is involved.
        residues = [0]
        for coordinate in point:
            residues = [(x + t * coordinate) % p for x in residues for t in range(p)]
        for i, residue in enumerate(residues):
            values[i] += sign * chi[residue]
    return values


def rank3_eigenvalue(a, b, c, p, chi):
    """Conic tangent formula, independent of the dot-product enumeration."""
    if (b * b - 4 * a * c) % p:
        return 0
    return p * chi[c if c else a]


def check(p, glued):
    chi = character(p)
    points = conic(p)
    if glued:
        dimension = 5
        first = [(x, y, z, 0, 0) for x, y, z in points]
        second = [(0, 0, z, x, y) for x, y, z in points]
        second_sign = -1
    else:
        dimension = 6
        first = [(x, y, z, 0, 0, 0) for x, y, z in points]
        second = [(0, 0, 0, x, y, z) for x, y, z in points]
        second_sign = 1

    combined = Counter(first)
    for v in second:
        combined[v] += second_sign
    symbol = {v: sign for v, sign in combined.items() if sign}
    assert set(symbol.values()) <= {-1, 1}
    assert len(symbol) == (2 * p if glued else 2 * (p + 1))

    spectrum = projection_table(p, dimension, symbol, chi)
    histogram = Counter(spectrum)
    assert sum(histogram.values()) == p ** dimension
    assert gcd(*histogram) == p
    for linear_form, value in zip(product(range(p), repeat=dimension), spectrum):
        a, b, c = linear_form[:3]
        if glued:
            d, e = linear_form[3:]
            second_dual = (d, e, c)
        else:
            second_dual = linear_form[3:]
        first_value = rank3_eigenvalue(a, b, c, p, chi)
        second_value = rank3_eigenvalue(*second_dual, p, chi)
        assert value == first_value + second_sign * second_value
    name = "glued pair" if glued else "direct sum"
    print(f"{name}, p={p}, rank={dimension}, directions={len(symbol)}, "
          f"outdegree={len(symbol) * (p - 1) // 2}")
    print(f"  spectrum / Gauss sum: {dict(sorted(histogram.items()))}")
    print(f"  checked all {p ** dimension} characters; spacing multiplier {p}")


if __name__ == "__main__":
    for prime in (7, 11):
        check(prime, glued=True)
    check(7, glued=False)

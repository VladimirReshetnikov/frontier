#!/usr/bin/env python3
"""Exact finite checks for the projective-conic Cayley theorem, using Python 3.

Run with python3 check_conic.py. Every spectral value below is an integer
after division by the quadratic Gauss sum. No floating-point arithmetic or
external modules are used.
"""

from collections import Counter
from itertools import combinations, product
from math import comb


def projective_points(p):
    """Represent each 1-space by the vector with first nonzero entry 1."""
    return ([(1, t, u) for t in range(p) for u in range(p)]
            + [(0, 1, t) for t in range(p)] + [(0, 0, 1)])


def quadratic_character(p):
    values = [-1] * p
    values[0] = 0
    for t in range(1, p):
        values[t * t % p] = 1
    return values


def dot(u, v, p):
    return sum(x * y for x, y in zip(u, v)) % p


def scale(s, v, p):
    return tuple(s * x % p for x in v)


def conic_points(p):
    return [(1, t, t * t % p) for t in range(p)] + [(0, 0, 1)]


def check_spectrum(p):
    """Compare every projective spectral readout with the tangent formula."""
    chi = quadratic_character(p)
    conic = conic_points(p)
    assert len(set(conic)) == p + 1
    tangent_count = 0
    for form in projective_points(p):
        a, b, c = form
        values = [dot(form, v, p) for v in conic]
        actual = sum(chi[z] for z in values)
        expected = 0
        if (b * b - 4 * a * c) % p == 0:
            expected = p * chi[c if c else a]
        assert actual == expected, (p, form, actual, expected)
        assert (actual != 0) == (values.count(0) == 1)
        tangent_count += (actual != 0)
    assert tangent_count == p + 1
    # A projective character direction contributes equally to the two signs.
    signed_multiplicity = tangent_count * (p - 1) // 2
    nullity = p**3 - 2 * signed_multiplicity
    assert signed_multiplicity == (p * p - 1) // 2
    print(f"{p:3} {p**3:9} {len(conic):7} {tangent_count:8} "
          f"{signed_multiplicity:11} {nullity:10}")


def check_square_kernel(p):
    """Compute S squared by convolution and compare at every displacement."""
    conic = conic_points(p)
    chi = quadratic_character(p)
    symbol = {scale(s, u, p): chi[s]
              for u in conic for s in range(1, p)}
    convolution = Counter()
    for x, sx in symbol.items():
        for y, sy in symbol.items():
            z = tuple((a + b) % p for a, b in zip(x, y))
            convolution[z] += sx * sy
    tangents = [form for form in projective_points(p)
                if sum(dot(form, u, p) == 0 for u in conic) == 1]
    for z in product(range(p), repeat=3):
        if z == (0, 0, 0):
            expected = -(p * p - 1)
        else:
            number_through = sum(dot(form, z, p) == 0 for form in tangents)
            assert number_through <= 2
            expected = p + 1 - p * number_through
        assert convolution[z] == expected, (p, z, convolution[z], expected)


def determinant(u, v, w):
    return (u[0] * (v[1] * w[2] - v[2] * w[1])
            - u[1] * (v[0] * w[2] - v[2] * w[0])
            + u[2] * (v[0] * w[1] - v[1] * w[0]))


def enumerate_small_ternary_symbols():
    """Test every orientation on at most four directions in the ternary host."""
    p = 3
    points = projective_points(p)
    chi = quadratic_character(p)
    table = [[chi[dot(u, v, p)] for v in points] for u in points]
    connected_minima = set()
    print("\np=3 exhaustive enumeration by number of occupied directions")
    print("directions      tested   p-divisible   connected")
    for m in range(1, 5):
        tested = divisible = connected = 0
        for ids in combinations(range(len(points)), m):
            vectors = [points[i] for i in ids]
            spanning = any(determinant(*triple) % p for triple in combinations(vectors, 3))
            for signs in product((-1, 1), repeat=m):
                tested += 1
                if any(sum(e * row[i] for e, i in zip(signs, ids)) % p
                       for row in table):
                    continue
                divisible += 1
                if spanning:
                    connected += 1
                    assert m == 4
                    positive_steps = frozenset(scale(e, v, p) for e, v in zip(signs, vectors))
                    connected_minima.add(positive_steps)
        assert tested == comb(13, m) * 2**m
        print(f"{m:10} {tested:11} {divisible:13} {connected:11}")
    assert len(connected_minima) == 468
    return connected_minima


def check_ternary_orbit(minima):
    """Construct the full GL(3,3) orbit independently and compare actual sets."""
    p = 3
    conic = conic_points(p)
    nonzero = [u for u in product(range(p), repeat=3) if any(u)]
    orbit = set()
    group_size = 0
    for u, v, w in product(nonzero, repeat=3):
        if determinant(u, v, w) % p == 0:
            continue
        group_size += 1
        image = frozenset(
            tuple((a * x + b * y + c * z) % p for x, y, z in zip(u, v, w))
            for a, b, c in conic
        )
        orbit.add(image)
    assert group_size == 11232
    assert orbit == minima
    print(f"GL(3,3) order {group_size}; canonical conic orbit {len(orbit)}.")
    print("Orbit equals the full set of connected minima (set equality).")


if __name__ == "__main__":
    print("Canonical conic, exact Fourier computation")
    print("  p  vertices  points  tangents  mult(each)    nullity")
    for prime in (3, 7, 11, 19, 23, 31, 43, 47, 59, 67, 71, 79, 83):
        check_spectrum(prime)
    for prime in (3, 7, 11):
        check_square_kernel(prime)
    print("S^2 verified by direct convolution for p = 3, 7, 11.")
    check_ternary_orbit(enumerate_small_ternary_symbols())

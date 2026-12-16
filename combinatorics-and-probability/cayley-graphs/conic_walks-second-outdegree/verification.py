#!/usr/bin/env python3
"""Exact finite checks for the connected Cayley minimum. Standard Python 3."""
from collections import Counter, defaultdict
from itertools import combinations, product
import json


def det(a, b, c):
    return (a[0] * (b[1] * c[2] - b[2] * c[1])
            - a[1] * (b[0] * c[2] - b[2] * c[0])
            + a[2] * (b[0] * c[1] - b[1] * c[0]))


def conic(p):
    return [(1, t, t*t % p) for t in range(p)] + [(0, 0, 1)]


def legendre(a, p):
    residue = pow(a % p, (p - 1)//2, p)
    return -1 if residue == p-1 else residue


def conic_spectrum(p):
    """Compute eigenvalues divided by the Gauss sum via signed projective sums."""
    directions = conic(p)
    character = [legendre(a, p) for a in range(p)]
    counts = Counter()
    for a, b, c in product(range(p), repeat=3):
        value = sum(character[(a*x + b*y + c*z) % p] for x, y, z in directions)
        # The quadratic at a rank-one dual point is a scalar times a square.
        expected = p * character[c or a] if (b*b - 4*a*c) % p == 0 else 0
        assert value == expected
        counts[value] += 1
    degree = (p*p-1)//2
    assert counts == {-p: degree, p: degree, 0: p**3 - 2*degree}
    return {"prime": p, "outdegree": degree, "spectrum_divided_by_gauss_sum":
            {str(k): counts[k] for k in sorted(counts)}}


def half_words(points):
    """Index sign words by their three-coordinate syndrome in GF(3)."""
    buckets = defaultdict(list)
    for signs in product((-1, 0, 1), repeat=len(points)):
        syndrome = tuple(sum(s*v[i] for s, v in zip(signs, points)) % 3
                         for i in range(3))
        buckets[syndrome].append(signs)
    return buckets


def p3_orbit(points):
    """Take every invertible linear image of the four actual outgoing steps."""
    index = {v: i for i, v in enumerate(points)}
    orbit = set()
    invertible = 0
    vectors = list(product(range(3), repeat=3))[1:]
    for a, b, c in product(vectors, repeat=3):
        if det(a, b, c) % 3 == 0:
            continue
        invertible += 1
        signs = [0]*len(points)
        for x, y, z in conic(3):
            w = tuple((x*a[i] + y*b[i] + z*c[i]) % 3 for i in range(3))
            lead = next(e for e in w if e)
            rep = tuple(lead*e % 3 for e in w)
            signs[index[rep]] = 1 if lead == 1 else -1
        orbit.add(tuple(signs))
    assert invertible == 11232
    return orbit


def exhaustive_p3():
    """At p=3 each projective direction has choices 0,+,- and k equals weight."""
    points = [v for v in product(range(3), repeat=3)
              if next((e for e in v if e), 0) == 1]
    assert len(points) == 13
    left, right = half_words(points[:6]), half_words(points[6:])
    feasible = 0
    connected = Counter()
    minimizers = set()
    # With chi(t) = t mod 3, all spectral sums are 0 mod 3 exactly when
    # sum s_i v_i = 0 mod 3. Joining opposite buckets covers every such word.
    for syndrome, prefixes in left.items():
        opposite = tuple(-x % 3 for x in syndrome)
        for prefix, suffix in product(prefixes, right[opposite]):
            signs = prefix + suffix
            feasible += 1
            support = [v for v, s in zip(points, signs) if s]
            if not any(det(*triple) % 3 for triple in combinations(support, 3)):
                continue
            degree = len(support)
            connected[degree] += 1
            if degree <= 4:
                minimizers.add(signs)
    orbit = p3_orbit(points)
    assert feasible == 3**10
    assert min(connected) == 4 and connected[4] == 468
    assert minimizers == orbit
    return {"ternary_words": 3**13, "spacing_divisible_words_including_zero": feasible,
            "connected_words_by_outdegree": {str(k): connected[k] for k in sorted(connected)},
            "minimizers": len(minimizers), "linear_images_of_model": len(orbit)}


def triangle_spectrum(p):
    """Check the triangle model on three sets of (p-1)/2 projective points."""
    squares = sorted({(x*x) % p for x in range(1, p)})
    points = [v for t in squares for v in ((1, -t, 0), (0, 1, -t), (-t, 0, 1))]
    directions = {tuple(e*pow(next(x for x in v if x % p), -1, p) % p for e in v)
                  for v in points}
    assert len(directions) == len(points) == 3*(p-1)//2
    assert any(det(*triple) % p for triple in combinations(points, 3))
    character = [legendre(a, p) for a in range(p)]
    counts = Counter()
    for a, b, c in product(range(p), repeat=3):
        counts[sum(character[(a*x + b*y + c*z) % p] for x, y, z in points)] += 1
    degree = len(directions)*(p-1)//2
    assert counts == {-p: degree, p: degree, 0: p**3 - 2*degree}
    return {"prime": p, "directions": len(directions), "outdegree": degree,
            "spectrum_divided_by_gauss_sum": {str(k): counts[k] for k in sorted(counts)}}


def next_layer_witness(p, points, expected_intersections):
    """Verify a signed model on p+2 directions by exact character evaluation.

    The chosen representative of every occupied direction has positive sign.
    Intersection counts use one normalized covector per projective line.
    """
    assert len(points) == p + 2
    assert any(det(*triple) % p for triple in combinations(points, 3))
    normalized = set()
    for v in points:
        lead = next(e for e in v if e % p)
        normalized.add(tuple(e*pow(lead, -1, p) % p for e in v))
    assert len(normalized) == len(points)
    spectrum = Counter()
    intersections = Counter()
    for u in product(range(p), repeat=3):
        residues = [sum(a*b for a, b in zip(u, v)) % p for v in points]
        spectrum[sum(legendre(a, p) for a in residues)] += 1
        if next((x for x in u if x), 0) == 1:
            intersections[residues.count(0)] += 1
    degree = (p + 2)*(p - 1)//2
    assert spectrum == {-p: degree, p: degree, 0: p**3 - 2*degree}
    assert intersections == expected_intersections
    return {"prime": p, "outdegree": degree, "positive_representatives": points,
            "lines_by_intersection_size": {str(k): intersections[k] for k in sorted(intersections)},
            "spectrum_divided_by_gauss_sum": {str(k): spectrum[k] for k in sorted(spectrum)}}


def incidence_certificate():
    """Check the linear combination implying 4*n_2 = (p+1)*(7-p).

    Rows count all lines, point/line incidences, ordered pairs on a line,
    and the even-intersection lines. The paper justifies the four rows
    for any candidate on p+2 directions at p >= 11.
    """
    rows = [(1, 1, 1, 1), (0, 1, 2, 3), (0, 0, 2, 6), (1, 0, 1, 0)]
    # Right-hand sides as polynomials with coefficients in ascending order.
    rhs = [(1, 1, 1), (2, 3, 1), (2, 3, 1), (2, 1, 0)]
    multipliers = (-3, 3, -1, 3)

    def combine(columns):
        return tuple(sum(m*t for m, t in zip(multipliers, col))
                     for col in zip(*columns))

    assert combine(rows) == (0, 0, 4, 0)
    assert combine(rhs) == (7, 6, -1)  # (p + 1)(7 - p)
    return {"multipliers": multipliers, "lhs_line_count_coefficients": combine(rows),
            "rhs_coefficients_in_ascending_powers": combine(rhs)}


def next_layer():
    ternary = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 0), (1, 1, 2)]
    hesse = [v for t in (1, 2, 4)
             for v in ((1, -t, 0), (0, 1, -t), (-t, 0, 1))]
    return [next_layer_witness(3, ternary, {0: 1, 1: 6, 2: 4, 3: 2}),
            next_layer_witness(7, hesse, {0: 9, 1: 36, 3: 12})]


if __name__ == "__main__":
    print(json.dumps({"p3_exhaustive": exhaustive_p3(),
                      "next_layer_witnesses": next_layer(),
                      "triangle_second_degrees": [triangle_spectrum(p) for p in (7, 11, 19, 23, 31)],
                      "next_layer_incidence_certificate": incidence_certificate(),
                      "conic_checks": [conic_spectrum(p) for p in (3, 7, 11, 19, 23, 31)]},
                     indent=2))

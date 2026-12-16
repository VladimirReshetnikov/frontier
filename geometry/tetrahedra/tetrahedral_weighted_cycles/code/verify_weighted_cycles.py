#!/usr/bin/env python3
"""Exact short certificate for a weighted four-corner inequality.

Python standard library only; all proof decisions use integers.

Claim. Let 0 <= a_i <= 561/500 and sum_i a_i = 2. Let N_ii=-a_i,
each row of N sum to 1, and for i != j impose

    a_i - 1/2 <= N_ij <= 7/6 - a_i/3.

Put Y_ij=N_ij+a_j, Y_ii=0, and let T_m be the sum of the two directed
three-cycle products on the three indices other than m. Then

    sum_m (2-a_m) T_m >= 9.

The row polytopes are hexagons with six vertex permutations of
(a_i-1/2, (1+a_i)/3, 7/6-a_i/3). Multiaffinity reduces the claim to
6^4 patterns. Simultaneous S4 relabeling reduces these to 60 orbits.
For each pattern, a degree-four polynomial is checked on 28 tetrahedra
covering the depth polytope. Nonnegative Bernstein coefficients certify
a tetrahedron; otherwise its longest edge is bisected exactly.

There is no external certificate, numerical optimizer, floating-point
arithmetic, or third-party dependency. The complete deterministic check
uses 1,974 nodes and 1,827 Bernstein-positive leaves, at depth at most 8.
"""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import factorial
import json


DEPTH_CAP = F(561, 500)
INITIAL_UNIT = 1500
MAX_DEPTH = 8
EDGE_INDICES = tuple(combinations(range(4), 2))
PERMUTATIONS = tuple(permutations(range(4)))
OFF_INDICES = tuple(tuple(j for j in range(4) if j != i) for i in range(4))
ASSIGNMENTS = tuple(product(range(4), repeat=4))
COUNTS = tuple(tuple(assignment.count(i) for i in range(4)) for assignment in ASSIGNMENTS)
MULTI_INDICES = tuple(sorted(set(COUNTS)))
GROUPS = tuple(MULTI_INDICES.index(counts) for counts in COUNTS)


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def product_int(values):
    value = 1
    for item in values:
        value *= item
    return value


MULTINOMIALS = tuple(factorial(4) // product_int(factorial(x) for x in alpha)
                    for alpha in MULTI_INDICES)


def determinant3(a, b, c):
    return (a[0] * (b[1] * c[2] - b[2] * c[1])
            - a[1] * (b[0] * c[2] - b[2] * c[0])
            + a[2] * (b[0] * c[1] - b[1] * c[0]))


def relabel(pattern, permutation):
    return tuple(pattern[4 * i + j] for i in permutation for j in permutation)


def pattern_orbits():
    """Enumerate all 1,296 row choices and verify the exact S4 orbit cover."""
    row_options = tuple(permutations((0, 1, 2)))
    all_patterns = set()
    for rows in product(row_options, repeat=4):
        matrix = [[9] * 4 for _ in range(4)]
        for i in range(4):
            for j, choice in zip(OFF_INDICES[i], rows[i]):
                matrix[i][j] = choice
        all_patterns.add(tuple(value for row in matrix for value in row))
    require(len(all_patterns) == 1296, "all independent row choices")

    buckets = {}
    for pattern in all_patterns:
        canonical = min(relabel(pattern, permutation) for permutation in PERMUTATIONS)
        buckets.setdefault(canonical, set()).add(pattern)
    require(len(buckets) == 60, "exact number of S4 orbits")
    for canonical, members in buckets.items():
        orbit = {relabel(canonical, permutation) for permutation in PERMUTATIONS}
        require(orbit == members, "every orbit is complete and exactly accounted for")
    require(set().union(*buckets.values()) == all_patterns, "no pattern omitted")
    histogram = Counter(len(members) for members in buckets.values())
    return tuple(sorted(buckets)), dict(sorted(histogram.items()))


def depth_tetrahedra():
    """An exact fan triangulation of {0<=a_i<=561/500, sum a_i=2}.

    Coordinates are integer numerators in units of 1/1500.
    The center is (1/2,...,1/2). There are four triangular upper facets
    a_i=561/500 and four hexagonal lower facets a_i=0. Each hexagon is
    triangulated from its center. Coning all boundary triangles to the
    interior center gives 4+4*6=28 tetrahedra.
    """
    unit = INITIAL_UNIT
    high = DEPTH_CAP * unit
    require(high.denominator == 1, "integral upper-facet numerator")
    high = high.numerator
    low = 2 * unit - high
    center = (unit // 2,) * 4
    require(1 < DEPTH_CAP < 2, "depth-polytope facet structure")
    require(0 < low < high, "triangular upper facets")

    vertices = set(permutations((high, low, 0, 0)))
    require(len(vertices) == 12, "all depth-polytope vertices")
    # Independently enumerate intersections of three active coordinate bounds.
    enumerated = set()
    for free in range(4):
        fixed = [i for i in range(4) if i != free]
        for bounds in product((0, high), repeat=3):
            point = [0] * 4
            for i, value in zip(fixed, bounds):
                point[i] = value
            point[free] = 2 * unit - sum(bounds)
            if 0 <= point[free] <= high:
                enumerated.add(tuple(point))
    require(enumerated == vertices, "depth vertex enumeration")

    tetrahedra = []
    for i in range(4):
        facet_vertices = []
        for j in range(4):
            if j != i:
                point = [0] * 4
                point[i], point[j] = high, low
                facet_vertices.append(tuple(point))
        require(set(facet_vertices) == {v for v in vertices if v[i] == high},
                "complete triangular upper facet")
        tetrahedra.append((center, *facet_vertices))

    for i in range(4):
        facet_center = tuple(0 if j == i else 2 * unit // 3 for j in range(4))
        facet_vertices = []
        for j in range(4):
            if j == i:
                continue
            for k in range(4):
                if k != i and k != j:
                    point = [0] * 4
                    point[j], point[k] = high, low
                    facet_vertices.append(tuple(point))
        require(set(facet_vertices) == {v for v in vertices if v[i] == 0},
                "complete hexagonal lower facet")
        edges = [(v, w) for v, w in combinations(facet_vertices, 2)
                 if any(j != i and v[j] == w[j] and v[j] in (0, high)
                        for j in range(4))]
        require(len(edges) == 6, "six boundary edges per hexagonal facet")
        degrees = Counter(vertex for edge in edges for vertex in edge)
        require(set(degrees) == set(facet_vertices) and set(degrees.values()) == {2},
                "hexagon boundary degrees")
        reached = {facet_vertices[0]}
        for _ in range(6):
            for v, w in edges:
                if v in reached or w in reached:
                    reached.update((v, w))
        require(reached == set(facet_vertices), "hexagon boundary connected")
        for v, w in edges:
            tetrahedra.append((center, facet_center, v, w))

    require(len(tetrahedra) == 28, "complete depth triangulation")
    volume_numerator = 0
    for tetrahedron in tetrahedra:
        require(all(sum(v) == 2 * unit and all(0 <= x <= high for x in v)
                    for v in tetrahedron), "all depth vertices feasible")
        edges = [tuple(tetrahedron[j][i] - tetrahedron[0][i] for i in range(3))
                 for j in range(1, 4)]
        determinant = abs(determinant3(*edges))
        require(determinant > 0, "nondegenerate depth tetrahedron")
        volume_numerator += determinant
    total_volume = F(volume_numerator, 6 * unit**3)
    expected_volume = (8 - 4 * (2 - DEPTH_CAP)**3) / 6
    require(total_volume == expected_volume, "independent depth-polytope volume check")
    return tuple(tetrahedra), total_volume


def bernstein_numerators(pattern, vertices, unit):
    """Ordinary monomial coefficients of Q^4(F-9) in barycentric variables.

    Q=3*unit makes every affine factor an integer at a tetrahedron vertex.
    Dividing coefficient alpha by multinomial(4;alpha) gives its scaled
    Bernstein coefficient. Thus coefficient nonnegativity is equivalent.
    """
    require(unit % 2 == 0, "even coordinate unit")
    scale = 3 * unit
    Y = [[[0] * 4 for _ in range(4)] for _ in range(4)]
    for vertex in range(4):
        a = vertices[vertex]
        for i in range(4):
            for j in OFF_INDICES[i]:
                choice = pattern[4 * i + j]
                if choice == 0:
                    n = 3 * a[i] - 3 * unit // 2
                elif choice == 1:
                    n = a[i] + unit
                elif choice == 2:
                    n = 7 * unit // 2 - a[i]
                else:
                    raise ArithmeticError("invalid row-vertex choice")
                Y[vertex][i][j] = n + 3 * a[j]

    coefficients = [0] * len(MULTI_INDICES)
    for omitted in range(4):
        i, j, k = OFF_INDICES[omitted]
        for x, y, z in ((i, j, k), (i, k, j)):
            factor0 = tuple(2 * scale - 3 * vertices[v][omitted] for v in range(4))
            factor1 = tuple(Y[v][x][y] for v in range(4))
            factor2 = tuple(Y[v][y][z] for v in range(4))
            factor3 = tuple(Y[v][z][x] for v in range(4))
            for (v0, v1, v2, v3), group in zip(ASSIGNMENTS, GROUPS):
                coefficients[group] += (factor0[v0] * factor1[v1]
                                        * factor2[v2] * factor3[v3])
    constant = 9 * scale**4
    return tuple(value - constant * multiplicity
                 for value, multiplicity in zip(coefficients, MULTINOMIALS))


def verify_cell(pattern, vertices, unit, depth, stats):
    stats["nodes"] += 1
    stats["maximum_depth"] = max(stats["maximum_depth"], depth)
    coefficients = bernstein_numerators(pattern, vertices, unit)
    if min(coefficients) >= 0:
        stats["leaves"] += 1
        stats["leaf_depth_histogram"][depth] += 1
        stats["zero_coefficients"] += sum(c == 0 for c in coefficients)
        return
    require(depth < MAX_DEPTH, "unresolved Bernstein cell at the fixed depth limit")
    stats["splits"] += 1
    i, j = max(EDGE_INDICES, key=lambda edge: sum(
        (vertices[edge[0]][coordinate] - vertices[edge[1]][coordinate])**2
        for coordinate in range(4)))
    doubled = [[2 * x for x in vertex] for vertex in vertices]
    midpoint = [vertices[i][k] + vertices[j][k] for k in range(4)]
    left = [vertex[:] for vertex in doubled]
    right = [vertex[:] for vertex in doubled]
    left[i], right[j] = midpoint, midpoint
    # Both child tetrahedra cover the parent; their interiors are disjoint.
    verify_cell(pattern, tuple(map(tuple, left)), 2 * unit, depth + 1, stats)
    verify_cell(pattern, tuple(map(tuple, right)), 2 * unit, depth + 1, stats)


def main():
    require((1 + DEPTH_CAP)**2 > F(9, 2), "rational envelope for elementary depth cap")
    require(DEPTH_CAP < F(5, 4), "positive width of every row hexagon")
    require(len(MULTI_INDICES) == 35, "degree-four simplex Bernstein basis")
    require(sum(MULTINOMIALS) == 4**4, "complete monomial coefficient enumeration")
    patterns, orbit_histogram = pattern_orbits()
    tetrahedra, depth_volume = depth_tetrahedra()
    stats = {"nodes": 0, "leaves": 0, "splits": 0, "maximum_depth": 0,
             "zero_coefficients": 0, "leaf_depth_histogram": Counter()}
    for pattern in patterns:
        for tetrahedron in tetrahedra:
            verify_cell(pattern, tetrahedron, INITIAL_UNIT, 0, stats)
    roots = len(patterns) * len(tetrahedra)
    require(stats["nodes"] == roots + 2 * stats["splits"], "forest node count")
    require(stats["leaves"] == roots + stats["splits"], "forest leaf count")
    require((roots, stats["nodes"], stats["leaves"], stats["splits"], stats["maximum_depth"])
            == (1680, 1974, 1827, 147, 8), "reproduced complete certificate counts")
    stats["leaf_depth_histogram"] = dict(sorted(stats["leaf_depth_histogram"].items()))
    output = {
        "status": "ALL EXACT CHECKS PASSED",
        "claim": "sum_m (2-a_m) T_m >= 9",
        "depth_cap": str(DEPTH_CAP),
        "raw_row_patterns": 1296,
        "symmetry_orbits": len(patterns),
        "orbit_size_histogram": orbit_histogram,
        "depth_polytope_vertices": 12,
        "initial_depth_tetrahedra": len(tetrahedra),
        "depth_polytope_coordinate_volume": str(depth_volume),
        "initial_cells": roots,
        "bernstein_coefficients_per_cell": len(MULTI_INDICES),
        "statistics": stats,
        "geometric_consequence": "Under the paired-excursion and elementary-corner reductions at tau=3/2, some corner has T>=3/2; hence v_* <= 9*(2/3)^(1/3).",
    }
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()

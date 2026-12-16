#!/usr/bin/env python3
"""Verify the final rectangular interpolation certificate exactly.

This checker uses only the Python standard library.  It does not import
SciPy, the numerical hull generator, or the portfolio verifier.  The
arithmetic exponent values are an explicit imported mathematical input;
the checker certifies their finite rational interpolation and rounding.
"""
from fractions import Fraction as Q
from itertools import combinations, permutations
from pathlib import Path
import hashlib
import json

ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / "data" / "rectangular_hull.json"
OUTPUT = ROOT / "results" / "hull_check.json"

def determinant(rows):
    a, b, c = rows
    return (a[0] * (b[1]*c[2] - b[2]*c[1])
            - a[1] * (b[0]*c[2] - b[2]*c[0])
            + a[2] * (b[0]*c[1] - b[1]*c[0]))

def imported_exponent(point):
    x, y, z = sorted(map(Q, point), reverse=True)
    if z == 0:
        return x + y
    positive = max(Q(0), (x+y)*z - x*y)
    return x + y + positive*positive/(4*x*y*z)

def interpolation_plane(points, values):
    divisor = determinant(points)
    assert divisor != 0, "Degenerate projected triangle"
    return tuple(Q(determinant([
        [values[i] if j == k else points[i][j] for j in range(3)]
        for i in range(3)]), divisor) for k in range(3))

def interiors_overlap(first, second):
    """Exact separating-axis test for two nondegenerate triangles."""
    for triangle in (first, second):
        for i in range(3):
            ax, ay = triangle[i]
            bx, by = triangle[(i+1) % 3]
            nx, ny = ay-by, bx-ax
            left = [nx*x + ny*y for x, y in first]
            right = [nx*x + ny*y for x, y in second]
            if max(left) <= min(right) or max(right) <= min(left):
                return False
    return True

def ceiling(value):
    return -((-value.numerator) // value.denominator)

def verify():
    raw = INPUT.read_bytes()
    data = json.loads(raw)
    grid = data["n"]
    denominator = data["scale"]
    assert grid == 20
    assert denominator == 1_000_000
    points = [tuple(p) for p in data["points"]]
    values = list(map(Q, data["values"]))
    expected = {(a, b, grid-a-b)
                for a in range(grid+1) for b in range(grid-a+1)}
    assert len(points) == len(values) == len(expected)
    assert set(points) == expected
    assert len(set(points)) == len(points)
    assert all(value == imported_exponent(point)
               for point, value in zip(points, values))

    groups = {}
    twice_area = Q(0)
    triangle_indices = set()
    for indices in data["triangles"]:
        assert len(indices) == len(set(indices)) == 3
        assert all(isinstance(i, int) and 0 <= i < len(points)
                   for i in indices)
        unordered = tuple(sorted(indices))
        assert unordered not in triangle_indices
        triangle_indices.add(unordered)
        triangle = [points[i] for i in indices]
        ordinates = [values[i] for i in indices]
        coefficients = interpolation_plane(triangle, ordinates)
        assert all(sum(c*x for c, x in zip(coefficients, point)) <= value
                   for point, value in zip(points, values))
        projected = tuple((p[0], p[1]) for p in triangle)
        groups.setdefault(coefficients, []).append(projected)
        twice_area += Q(abs(determinant(triangle)), grid)

    assert twice_area == grid*grid
    coplanar_pairs = 0
    for triangles in groups.values():
        for first, second in combinations(triangles, 2):
            coplanar_pairs += 1
            assert not interiors_overlap(first, second)

    # Different supporting planes cannot overlap in projected interior:
    # at a common interior point, positive barycentric averaging gives
    # opposite inequalities; equality then forces the two planes to
    # agree at every vertex of a nondegenerate triangle.
    # The checked coplanar disjointness and exact area therefore prove
    # that the closed triangles cover the entire simplex.

    declared = {tuple(map(Q, row)) for row in data["planes"]}
    assert declared == set(groups)
    assert all(all(Q(0) <= c <= Q(1) for c in row) for row in declared)

    rounded = {tuple(max(0, ceiling(c*denominator)) for c in row)
               for row in declared}
    rounded = {row for triple in rounded for row in permutations(triple)}
    retained = {row for row in rounded
                if not any(row != other and
                           all(a <= b for a, b in zip(row, other))
                           for other in rounded)}
    stored = [tuple(row) for row in data["supports"]]
    assert len(stored) == len(set(stored))
    assert set(stored) == retained
    assert all(min(row) >= 0 for row in stored)
    assert set(permutations((0, denominator, denominator))) <= set(stored)

    # Portfolio arithmetic uses these shifted supports, not the
    # unshifted rounding data.  Adding one unit to EVERY coordinate
    # provides a fixed 10^-6 slack per unit of total logarithmic width.
    arithmetic = [tuple(a+1 for a in row) for row in stored]
    slack = Q(1, denominator)
    assert all(any(all(Q(row[i], denominator) >= plane[i]+slack
                       for i in range(3))
                   for row in arithmetic)
               for plane in declared)

    return {
        "passed": True,
        "input": "data/rectangular_hull.json",
        "sha256": hashlib.sha256(raw).hexdigest(),
        "grid": grid,
        "denominator": denominator,
        "grid_points": len(points),
        "triangles": len(triangle_indices),
        "exact_supporting_planes": len(declared),
        "retained_rounded_supports": len(stored),
        "twice_projected_area": str(twice_area),
        "coplanar_pairs_checked": coplanar_pairs,
        "supporting_plane_inequalities_checked":
            len(data["triangles"])*len(points),
        "arithmetic_support_increment": [1, 1, 1],
        "uniform_slack_per_total_log_width": str(slack),
        "uses_floating_point": False,
        "external_dependencies": [],
        "scope": ("Exact finite interpolation, simplex coverage, symmetry, "
                  "domination pruning and upward rounding. The matrix "
                  "multiplication exponent theorem is an imported premise.")
    }

if __name__ == "__main__":
    result = verify()
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    OUTPUT.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


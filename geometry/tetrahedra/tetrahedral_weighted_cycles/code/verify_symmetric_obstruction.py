#!/usr/bin/env python3
"""Exact finite checks for the symmetric contact-configuration obstruction.

Python standard library only.  This is a check of a relaxed contact model,
not a counterexample to a universal tetrahedral-enclosure inequality.

The matrix N has rows equal to the P-barycentric coordinates of c_i.  For
each omitted role m, all q_i=(1-s)v_w+s*c_i (w != i, s in the stated grid)
are enumerated.  Only triples whose six coordinate gaps are nonnegative
are admissible.  Every operation below is an exact rational operation.
"""

from fractions import Fraction as F
from itertools import combinations, product
import json


VERTICES = (
    (F(1), F(1), F(1)),
    (F(1), F(-1), F(-1)),
    (F(-1), F(1), F(-1)),
    (F(-1), F(-1), F(1)),
)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0])


def det(a, b, c):
    return dot(a, cross(b, c))


def contact_matrix(e):
    a, b, d = -F(1, 2), -F(1, 2) + 2 * e, 1 - e
    return ((a, b, d, d), (b, a, d, d),
            (d, d, a, b), (d, d, b, a))


def check_configuration(N):
    assert len(N) == 4 and all(len(row) == 4 for row in N)
    assert all(sum(row) == 1 for row in N)
    assert all(N[i][i] == -F(1, 2) for i in range(4))
    assert all(-F(1, 2) <= value <= 1 for row in N for value in row)
    assert all(N[i][j] >= N[j][j] for i in range(4) for j in range(4))
    assert 1 - sum(N[i][i] for i in range(4)) == 3


def candidate_points(N, grid):
    result = []
    for i in range(4):
        candidates = []
        seen = set()
        for s in grid:
            for w in range(4):
                if w == i:
                    continue
                q = tuple(s * N[i][j] + (1 - s) * int(w == j)
                          for j in range(4))
                if q in seen:
                    continue
                seen.add(q)
                candidates.append((q, s, w))
        result.append(candidates)
    return result


def corner_search(N, grid):
    candidates = candidate_points(N, grid)
    maximum = F(-1)
    winner = None
    tested = admissible = attaining = 0
    for omitted in range(4):
        roles = tuple(i for i in range(4) if i != omitted)
        for choices in product(*(candidates[i] for i in roles)):
            tested += 1
            q = [choice[0] for choice in choices]
            G = tuple(tuple(q[x][roles[y]] - q[y][roles[y]]
                            for y in range(3)) for x in range(3))
            assert all(G[i][i] == 0 for i in range(3))
            if any(value < 0 for row in G for value in row):
                continue
            admissible += 1
            T = G[0][1] * G[1][2] * G[2][0] + G[0][2] * G[2][1] * G[1][0]
            if T > maximum:
                maximum = T
                attaining = 1
                winner = {
                    "omitted": omitted,
                    "roles": roles,
                    "q_i_descriptions": [
                        {"role_i": i, "contact_weight_s": str(choice[1]),
                         "vertex_w": choice[2]}
                        for i, choice in zip(roles, choices)
                    ],
                    "gap_matrix": [[str(value) for value in row] for row in G],
                }
            elif T == maximum:
                attaining += 1
    return {
        "grid": [str(s) for s in grid],
        "candidates_per_role": [len(row) for row in candidates],
        "triples_tested": tested,
        "admissible_triples": admissible,
        "max_T": str(maximum),
        "attaining_triples": attaining,
        "first_attainment": winner,
    }, maximum


def hull_geometry(N, e):
    points = VERTICES + tuple(tuple(sum(row[j] * VERTICES[j][d] for j in range(4))
                                    for d in range(3)) for row in N)
    # Enumerate all supporting triples.  Every facet is verified to be a
    # triangle, so the resulting list is a complete, nonoverlapping surface
    # triangulation.  The origin is strictly inside P, hence inside H.
    facets = []
    for ids in combinations(range(8), 3):
        p, q, r = (points[i] for i in ids)
        n = cross(sub(q, p), sub(r, p))
        if n == (0, 0, 0):
            continue
        sides = [dot(n, sub(x, p)) for x in points]
        if not (all(s <= 0 for s in sides) or all(s >= 0 for s in sides)):
            continue
        assert sum(s == 0 for s in sides) == 3
        assert dot(n, p) != 0
        facets.append(ids)
    assert len(facets) == 12
    volume = sum(abs(det(*(points[i] for i in ids))) for ids in facets) / 6
    assert volume == F(8, 3) * (3 + 4 * e - 8 * e * e)

    # Explicit tetrahedron W of volume less than 72 containing H.
    # Write y_i=(z_i+1/2)/3, so the opposite tetrahedron 3P is y_i>=0.
    # Keep y_1,y_2,y_3>=0 and replace y_0>=0 by
    # 30*y_0-10*y_1+y_2+y_3>=0.
    # Equivalently, (4/3)y_1+(29/30)y_2+(29/30)y_3<=1.
    barycentric_points = tuple(tuple(F(int(i == j)) for j in range(4))
                               for i in range(4)) + N
    slacks = []
    for row in barycentric_points:
        y = tuple((z + F(1, 2)) / 3 for z in row)
        assert sum(y) == 1
        assert all(y[j] >= 0 for j in (1, 2, 3))
        slack = 30 * y[0] - 10 * y[1] + y[2] + y[3]
        assert slack >= 0
        slacks.append(slack)
    factor = F(4, 3) * F(29, 30) ** 2
    enclosing_volume = F(72) / factor
    assert factor == F(841, 675)
    assert enclosing_volume == F(48600, 841) < 72
    return {
        "vertices_in_cartesian_coordinates": [[str(x) for x in p] for p in points],
        "triangular_facets": facets,
        "hull_volume": str(volume),
        "hull_volume_over_P": str(volume / F(8, 3)),
        "explicit_smaller_enclosure_volume": str(enclosing_volume),
        "new_facet_slacks": [str(s) for s in slacks],
    }


def main():
    tests = (
        (F(3, 25), (F(0), F(1, 2), F(1)), F(33, 25)),
        (F(1, 10), tuple(F(i, 5) for i in range(6)), F(4512, 3125)),
    )
    output = []
    for e, grid, expected in tests:
        N = contact_matrix(e)
        check_configuration(N)
        result, maximum = corner_search(N, grid)
        assert maximum == expected
        assert maximum < F(3, 2)
        result["e"] = str(e)
        result["contact_matrix"] = [[str(x) for x in row] for row in N]
        result["geometry"] = hull_geometry(N, e)
        output.append(result)
    print(json.dumps({"status": "PASS", "scope": "relaxed contact model only", "examples": output}, indent=2))


if __name__ == "__main__":
    main()

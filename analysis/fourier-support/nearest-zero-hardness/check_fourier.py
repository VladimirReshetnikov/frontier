#!/usr/bin/env python3
"""Exact checks of the four-coordinate reduction on two seven-vertex hypergraphs.

Run with Python >=3.9. All values used for certificates are integers or
fractions. The printed distance uses the sign cube with coordinates +/-1.
"""
from fractions import Fraction
from itertools import product
from math import lcm


def inverse(matrix):
    """Gauss-Jordan inversion over the rationals."""
    n = len(matrix)
    rows = [
        list(map(Fraction, row)) + [Fraction(i == j) for j in range(n)]
        for i, row in enumerate(matrix)
    ]
    for k in range(n):
        pivot = next(i for i in range(k, n) if rows[i][k])
        rows[k], rows[pivot] = rows[pivot], rows[k]
        factor = rows[k][k]
        rows[k] = [x / factor for x in rows[k]]
        for i in range(n):
            if i != k:
                factor = rows[i][k]
                rows[i] = [x - factor * y for x, y in zip(rows[i], rows[k])]
    return [row[n:] for row in rows]


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def signs(n):
    return product((-1, 1), repeat=n)


def inspect(name, edges, expected_bad):
    # Dense matrix B maps the seven vertex variables to occurrence coordinates
    # followed, in each block, by minus the sum of the three vertex variables.
    n = 7
    rows = []
    for edge in edges:
        rows.extend([int(i == v) for i in range(n)] for v in edge)
        rows.append([-int(i in edge) for i in range(n)])
    cols = list(zip(*rows))
    gram = [[dot(u, v) for v in cols] for u in cols]
    inv = inverse(gram)
    denom = lcm(*(entry.denominator for row in inv for entry in row))
    numer = [[int(denom * entry) for entry in row] for row in inv]

    # Compute the projector in scaled integer form, P = proj_num / denom.
    center = [[dot(row, col) for col in zip(*numer)] for row in rows]
    proj_num = [[dot(row, col) for col in rows] for row in center]
    m = len(rows)
    assert all(proj_num[i][i] > 0 for i in range(m))
    assert proj_num == [list(col) for col in zip(*proj_num)]
    assert all(dot(proj_num[i], proj_num[j]) == denom * proj_num[i][j]
               for i in range(m) for j in range(m))

    # For each x in range(B), occurrence entries for a vertex are equal.
    # A nearest sign corner can therefore be chosen with common signs on
    # its occurrences (including ties at zero). This suffices also at a
    # global minimizing pair. Enumerate the 2^7 vertex signs and, separately,
    # all 2^|edges| private slack signs. For a sign vector s,
    # dist(s, range(B))^2 = m - (B^T s)^T (B^T B)^(-1) (B^T s).
    min_cost = None
    min_bad = len(edges)
    witnesses = 0
    for vertex in signs(n):
        edge_sums = [sum(vertex[j] for j in edge) for edge in edges]
        bad = sum(abs(total) == 3 for total in edge_sums)
        min_bad = min(min_bad, bad)
        if bad == 0:
            corner = [value for edge, total in zip(edges, edge_sums)
                      for value in [*(vertex[j] for j in edge), -total]]
            assert all(abs(value) == 1 for value in corner)
            assert [dot(row, corner) for row in proj_num] == [
                denom * value for value in corner]
            witnesses += 1
        for slack in signs(len(edges)):
            rhs = [0] * n
            for edge, slack_sign in zip(edges, slack):
                for v in edge:
                    rhs[v] += vertex[v] - slack_sign
            proj_sq_num = dot(rhs, (dot(row, rhs) for row in numer))
            cost = denom * m - proj_sq_num
            if min_cost is None or cost < min_cost:
                min_cost = cost
    distance_sq = Fraction(min_cost, denom)
    assert min_bad == expected_bad
    assert (witnesses > 0) == (distance_sq == 0)
    assert distance_sq >= min_bad
    print(f"{name}: {n} vertices, {len(edges)} triples, {m} coordinates")
    print(f"  optimal split: {len(edges) - min_bad}/{len(edges)} triples")
    print(f"  sign vertices in the subspace: {witnesses}")
    print(f"  squared Euclidean distance from sign cube to subspace: {distance_sq}")
    print(f"  signed corners tested after occurrence compression: {2**(n+len(edges))}")
    print(f"  rational projector: rank {n}, nonzero columns, P^2=P=P^T verified")
    return distance_sq


def main():
    # The difference set {0,1,3} in Z/7Z gives the Fano plane's seven lines.
    fano = [tuple((i+j) % 7 for j in (0, 1, 3)) for i in range(7)]
    assert len({tuple(sorted((u, v))) for edge in fano
                for i, u in enumerate(edge) for v in edge[i+1:]}) == 21
    inspect("Fano plane", fano, 1)
    inspect("Fano plane with one line removed", fano[:-1], 0)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Exact finite checks supporting tetrahedral_enclosure.tex.

Uses only the Python standard library. These checks supplement the proofs;
they do not decide the universal enclosure conjecture.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import pi, sqrt


def det3_columns(a, b, c):
    return (a[0] * (b[1] * c[2] - b[2] * c[1])
            - b[0] * (a[1] * c[2] - a[2] * c[1])
            + c[0] * (a[1] * b[2] - a[2] * b[1]))


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def volume(vertices):
    a, b, c, d = vertices
    return abs(det3_columns(sub(b, a), sub(c, a), sub(d, a))) / F(6)


def barycentric(vertices, point):
    a, b, c, d = vertices
    u, v, w, x = sub(b, a), sub(c, a), sub(d, a), sub(point, a)
    denom = det3_columns(u, v, w)
    t = (F(det3_columns(x, v, w), denom),
         F(det3_columns(u, x, w), denom),
         F(det3_columns(u, v, x), denom))
    return (1 - sum(t),) + t


def contains(vertices, points):
    return all(min(barycentric(vertices, p)) >= 0 for p in points)


def main():
    roots = []
    for p in range(4):
        for q in range(4):
            if p != q:
                roots.append(tuple(int(i == p) - int(i == q) for i in range(3)))
    histogram = Counter(det3_columns(*cols) for cols in product(roots, repeat=3))
    assert histogram == Counter({0: 960, -1: 384, 1: 384})
    print('Reduced root determinants (all 12^3 = 1728 ordered triples):')
    for value in sorted(histogram):
        print(f'  determinant {value:2}: {histogram[value]}')

    cube = tuple(product((F(0), F(1)), repeat=3))
    corner = ((0, 0, 0), (3, 0, 0), (0, 3, 0), (0, 0, 3))
    assert contains(corner, cube)
    assert volume(corner) == F(9, 2)
    print(f'Corner enclosure: all 8 cube vertices contained; volume = {volume(corner)}')

    path = ((0, -1, -2), (0, -1, 1), (0, 2, 1), (3, 2, 1))
    assert contains(path, cube)
    assert volume(path) == F(9, 2)
    print(f'Path enclosure: all 8 cube vertices contained; volume = {volume(path)}')

    centered_cube = tuple(product((F(-1, 2), F(1, 2)), repeat=3))
    signs = ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))
    regular = tuple(tuple(F(3, 2) * x for x in s) for s in signs)
    assert contains(regular, centered_cube)
    assert volume(regular) == 9
    face_centroids = tuple(tuple(sum(v[k] for v in face) / F(3) for k in range(3))
                           for face in combinations(regular, 3))
    assert all(c in centered_cube for c in face_centroids)
    print('Regular enclosure: volume = 9; every facet centroid is a cube vertex')
    print(f'Facet-centroid simplex / original tetrahedron volume = '
          f'{volume(face_centroids) / volume(regular)}')
    assert volume(face_centroids) / volume(regular) == F(1, 27)

    gradients = ((F(1, 3), 0, 0), (0, F(1, 3), 0), (0, 0, F(1, 3)),
                 (F(-1, 3), F(-1, 3), F(-1, 3)))
    budget = sum(abs(x) for row in gradients for x in row)
    assert budget == 2
    determinant = det3_columns(*zip(*gradients[:3]))
    assert determinant == F(1, 27)
    print(f'Equality case: gradient l1 budget = {budget}; determinant = {determinant}')
    print(f'Ball ratio 6*sqrt(3)/pi = {6 * sqrt(3) / pi:.12f}')
    print('All exact checks passed. The universal 9/2 conjecture remains unproved here.')


if __name__ == '__main__':
    main()

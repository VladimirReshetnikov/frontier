"""Exact boundary checks for Dynamic inversion, graph updates and fault oracles."""

from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import prod


def det(a):
    indices = range(len(a))
    return sum((-1)**sum(p[j] < p[i] for i in indices for j in range(i+1, len(a)))
               * prod(a[i][p[i]] for i in indices) for p in permutations(indices))


def test():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    left, right = Q(80667, 100000), Q(80668, 100000)
    for m, sign in [(left, -1), (right, 1)]:
        v = 1 + 1/(4*m) - m
        assert m/(1+m) < v < m
        p = 16*m**6 - 96*m**5 + 168*m**4 - 48*m**3 - 31*m**2 + 2*m + 1
        assert p*sign > 0
        assert 4*m*v*(2*v-1) - ((1+m)*v-m)**2 == -p/(16*m*m)
    for x, sign in [(Q("1.19273"), -1), (Q("1.19274"), 1)]:
        assert sign*(16*x**3 - 4*x**2 + 8*x - 31) > 0

    # A simultaneous pair of changes can cross a singular intermediate.
    assert det([[1, 1], [0, 1]]) == 1
    assert det([[0, 1], [0, 1]]) == 0
    assert det([[0, 1], [1, 1]]) == -1

    # A single edge and an isolated vertex have no perfect matching.
    # Completing its Tutte matrix by E33 allows the vertex deletion oracle.
    t = [[0, 1, 0], [-1, 0, 0], [0, 0, 0]]
    assert det(t) == 0
    t[2][2] = 1
    assert det(t) == 1
    inv = [[0, -1, 0], [1, 0, 0], [0, 0, 1]]
    # Compare K with the principal survivor determinant. The first change
    # always undoes the completion. A second additive change is arbitrary.
    calls = 0
    for i, j, z in product(range(3), range(3), [-1, 0, 1]):
        for length in range(4):
            for deleted in combinations(range(3), length):
                keep = [k for k in range(3) if k not in deleted]
                a = [row[:] for row in t]
                a[2][2] -= 1
                a[i][j] += z
                expected = det([[a[r][c] for c in keep] for r in keep])
                left = [2, i, *deleted]
                right = [2, j, *deleted]
                scale = [-1, z] + [1]*length
                kernel = [[scale[r]*inv[u][v] + int(r == c and r < 2)
                           for c, v in enumerate(left)] for r, u in enumerate(right)]
                assert expected == det(t)*det(kernel)
                calls += 1

    # Two independent coefficients can be loaded, tested and reset.
    for w, x, y in product(range(-2, 3), repeat=3):
        assert det([[1, w, 0], [0, 1, y], [x, 0, 1]]) == 1 + x*w*y
        assert det([[1, w, 0], [0, 1, 0], [0, 0, 1]]) == 1
    print(f"Checked {calls} mixed kernels, two root brackets and scalar determinant identities.")


if __name__ == "__main__":
    test()

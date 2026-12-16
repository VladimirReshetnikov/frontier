#!/usr/bin/env python3
"""Exact checks for the vertex-cone method. Run with Python 3.9 or later.

Each row describes a.x <= b, with integral a and rational b. Vertex discovery
uses exact rational intersections. Where requested, a small outward perturbation
after flooring makes the polytope simple without changing any lattice point.
We retain the original integer row normals for all cone computations.

For each vertex basis B, the common slack period is delta = |det B|. We compute
the numerator by a finite-group recurrence on truncated exponential series
and independently check it by enumerating the residue box. After adding all
vertex contributions we check cancellation of every negative Laurent power
and compare the count and directional moments with direct enumeration in the
original polytope. These exhaustive checks are meant only for small examples.
"""

from fractions import Fraction as Q
from itertools import combinations, count, product
from math import factorial, floor


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def basis_data(B):
    """Return the absolute determinant and the rational inverse, or None."""
    d = len(B)
    a = [list(map(Q, row)) + [Q(i == j) for j in range(d)]
         for i, row in enumerate(B)]
    det = Q(1)
    for j in range(d):
        pivot = next((i for i in range(j, d) if a[i][j]), None)
        if pivot is None:
            return None
        a[j], a[pivot] = a[pivot], a[j]
        p = a[j][j]
        det *= p  # Only the absolute determinant is needed.
        a[j] = [x / p for x in a[j]]
        for i in range(d):
            if i != j:
                a[i] = [x - a[i][j] * y for x, y in zip(a[i], a[j])]
    return int(abs(det)), [row[d:] for row in a]


def vertices(A, b, perturb):
    d = len(A[0])
    if perturb:
        # In a minimal dependence among <= d+1 active rows, the integral
        # coefficients can be chosen as minors, strictly smaller than base.
        # Clearing the perturbation denominators and reducing modulo base
        # rules out the last nonzero coefficient of such a dependence.
        base = 2 + factorial(d) * max(1, max(abs(x) for row in A for x in row)) ** d
        b = [floor(u) + Q(1, base ** (i + 1)) for i, u in enumerate(b)]
    for I in combinations(range(len(A)), d):
        data = basis_data([A[i] for i in I])
        if data is None:
            continue
        delta, inverse = data
        rhs = [b[i] for i in I]
        vertex = [dot(row, rhs) for row in inverse]
        gaps = [u - dot(a, vertex) for a, u in zip(A, b)]
        if min(gaps) >= 0:
            require(gaps.count(0) == d, "nonsimple vertex: enable perturbation")
            yield delta, inverse, tuple(map(floor, rhs))


# Coefficients in Q[t]/(t^(p+1)), in ascending order.
def exp_series(a, p):
    return [Q(a) ** k / factorial(k) for k in range(p + 1)]


def add(a, b):
    return [x + y for x, y in zip(a, b)]


def mul(a, b):
    return [sum(a[i] * b[k - i] for i in range(k + 1)) for k in range(len(a))]


def regular_factor(r, p):
    """Series t/(1-exp(r*t)), obtained by inverting (1-exp(r*t))/t."""
    f = [-v for v in exp_series(r, p + 1)[1:]]
    g = [1 / f[0]]
    for k in range(1, p + 1):
        g.append(-sum(f[i] * g[k - i] for i in range(1, k + 1)) / f[0])
    return g


def numerator(delta, inverse, rhs, alpha, p):
    """Filter slacks s with [s]=[rhs] in Z^d / B Z^d and 0 <= s_i < delta."""
    d = len(rhs)
    # delta B^{-1} mod delta has kernel B Z^d. Its columns encode [e_i].
    V = [tuple(int(delta * x) for x in column) for column in zip(*inverse)]

    def shift(g, v):
        return tuple((x + y) % delta for x, y in zip(g, v))

    def residue(s):
        return tuple(dot(row, s) % delta for row in zip(*V))

    origin = (0,) * d
    group = {origin}
    todo = [origin]
    while todo:
        g = todo.pop()
        for v in V:
            h = shift(g, v)
            if h not in group:
                group.add(h)
                todo.append(h)
    require(len(group) == delta, "incorrect quotient size")

    zero = [Q(0)] * (p + 1)
    one = exp_series(0, p)
    F = {g: zero for g in group}
    F[origin] = one
    for v, a in zip(V, alpha):
        # H(g) = sum_{0 <= j < delta} z^j F(g-jv), z = exp(a*t).
        # On each orbit initialize once, then slide this sum one step.
        z = exp_series(a, p)
        correction = add(one, [-x for x in exp_series(delta * a, p)])
        H = {}
        repeat = None
        for start in group:
            if start in H:
                continue
            orbit = [start]
            g = shift(start, v)
            while g != start:
                orbit.append(g)
                g = shift(g, v)
            h = len(orbit)
            if repeat is None:
                repeat = zero
                for j in range(0, delta, h):
                    repeat = add(repeat, exp_series(a * j, p))
            first = zero
            for j in reversed(range(h)):
                first = add(mul(z, first), F[orbit[-j]])
            H[start] = mul(first, repeat)
            for old, new in zip(orbit, orbit[1:]):
                H[new] = add(mul(z, H[old]), mul(correction, F[new]))
        F = H

    target = residue(rhs)
    direct = zero
    for s in product(range(delta), repeat=d):
        if residue(s) == target:
            direct = add(direct, exp_series(dot(alpha, s), p))
    require(F[target] == direct, "residue-box numerator mismatch")
    return F[target]


def cone_series(data, c, p):
    """Return t^d times the cone generating function at X_j=exp(c_j*t)."""
    delta, inverse, rhs = data
    alpha = [-dot(c, column) for column in zip(*inverse)]
    series = numerator(delta, inverse, rhs, alpha, p)
    series = mul(series, exp_series(-dot(alpha, rhs), p))
    for a in alpha:
        series = mul(series, regular_factor(delta * a, p))
    return series


def check(name, rows, box, perturb=False, order=4):
    A = [row[:-1] for row in rows]
    b = [Q(row[-1]) for row in rows]
    d = len(A[0])
    cones = list(vertices(A, b, perturb))
    require(cones, f"{name}: expected at least one vertex")
    # Pick a common direction nonorthogonal to every cone ray.
    for m in count(2):
        c = tuple(m ** i for i in range(d))
        if all(dot(c, col) for _, inv, _ in cones for col in zip(*inv)):
            break
    total = [Q(0)] * (d + order + 1)
    for data in cones:
        total = add(total, cone_series(data, c, d + order))
    require(not any(total[:d]), f"{name}: poles failed to cancel")
    actual = [factorial(k) * total[d + k] for k in range(order + 1)]

    # The supplied inclusive boxes contain the original polytopes.
    expected = [0] * (order + 1)
    for point in product(*(range(lo, hi + 1) for lo, hi in box)):
        if all(dot(a, point) <= u for a, u in zip(A, b)):
            value = dot(c, point)
            for k in range(order + 1):
                expected[k] += value ** k
    require(actual == expected, f"{name}: got {actual}, expected {expected}")
    print(f"{name}: {len(cones)} cones, c={c}, moments 0..{order} = {expected}")


def main():
    check("rational triangle",
          [(-1, 0, 0), (0, -1, 0), (2, 3, Q(17, 2))],
          [(0, 5), (0, 3)])
    check("rational polygon",
          [(-2, 0, Q(5, 2)), (0, -3, Q(-1, 2)), (2, -1, Q(7, 2)),
           (1, 2, Q(19, 2)), (-1, 1, 4)],
          [(-2, 4), (0, 6)])
    check("lattice-free rectangle",
          [(-3, 0, -1), (3, 0, 2), (0, -1, 1), (0, 1, 4)],
          [(0, 1), (-1, 4)])
    check("noncyclic quotient",
          [(-2, 0, 0, 3), (0, -2, 0, 3), (0, 0, -2, 3), (2, 2, 2, 8)],
          [(-2, 7)] * 3)
    check("square pyramid, perturbed apex",
          [(1, 0, -1, 0), (-1, 0, -1, 0), (0, 1, -1, 0),
           (0, -1, -1, 0), (0, 0, 1, 3)],
          [(-3, 3), (-3, 3), (0, 3)], perturb=True)
    check("segment, perturbed equalities",
          [(1, -1, 0), (-1, 1, 0), (2, -2, 0), (-2, 0, 3), (3, 0, 11)],
          [(-2, 4)] * 2, perturb=True)
    print("All residue sums, pole cancellations, counts and moments passed.")


if __name__ == "__main__":
    main()

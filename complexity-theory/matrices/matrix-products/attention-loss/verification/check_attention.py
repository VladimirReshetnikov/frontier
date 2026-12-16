#!/usr/bin/env python3
"""Exact finite checks for the circuit bounds for tied attention.

Run with Python 3.9 or later. No third-party packages are needed. The checks
concern finite steps of the proof. They neither estimate running times
nor certify functional transcendence or the asymptotic lower bounds.
"""

from fractions import Fraction as Q
from itertools import combinations_with_replacement
from random import Random


def check_supports(n, causal, last_only):
    """Rank over Q of within-row differences of unordered score slots."""
    slots = list(combinations_with_replacement(range(n), 2))
    pivots = {}
    for i in ([n - 1] if last_only else range(n)):
        for j in range(i + 1 if causal else n):
            if j == i:
                continue
            row = [Q(0)] * len(slots)
            row[slots.index(tuple(sorted((i, j))))] = Q(1)
            row[slots.index((i, i))] = Q(-1)
            for k, value in enumerate(row):
                if value:
                    if k not in pivots:
                        pivots[k] = [x / value for x in row]
                        break
                    row[:] = [x - value*y for x, y in zip(row, pivots[k])]
    expected = n*(n-1)//2 if causal else n*(n+1)//2 - 1
    assert len(pivots) == (n - 1 if last_only else expected)


def check_mask_formula(n):
    """Compare the component formula to explicit row differences over Q."""
    slots = list(combinations_with_replacement(range(n), 2))
    directed = [(i, j) for i in range(n) for j in range(n) if i != j]
    pairs = {edge: slots.index(tuple(sorted(edge))) for edge in directed}
    loops = [slots.index((i, i)) for i in range(n)]
    for mask in range(1 << len(directed)):
        # Missing rows of a reach set are equivalent to singleton rows.
        edges = [edge for k, edge in enumerate(directed) if mask >> k & 1]
        by_row = [{loops[i]} for i in range(n)]
        pivots = {}
        for i, j in edges:
            by_row[i].add(pairs[i, j])
            row = {loops[i]: Q(-1), pairs[i, j]: Q(1)}
            while row:
                k = min(row)
                factor = row[k]
                if k not in pivots:
                    pivots[k] = {u: a / factor for u, a in row.items()}
                    break
                for u, a in pivots[k].items():
                    row[u] = row.get(u, 0) - factor*a
                    if not row[u]:
                        del row[u]
        components = []
        for positions in by_row:
            if len(positions) < 2:
                continue
            remaining = []
            for component in components:
                if component & positions:
                    positions |= component
                else:
                    remaining.append(component)
            components = remaining + [positions]
        expected = sum(len(c) - 1 for c in components)
        assert len(pivots) == expected, (n, mask, expected)
    return 1 << len(directed)


def check_suffixes():
    """Enumerate backwards reachability and count visible scores."""
    count = 0
    for n in range(2, 21):
        for width in range(2, n+1):
            keys = [set(range(max(0, i+1-width), i+1)) for i in range(n)]
            suffix = {n-1}
            for distance in range(n+1):
                length = min(n, 1+distance*(width-1))
                assert suffix == set(range(n-length, n))
                degrees = sum(len(keys[i])-1 for i in suffix)
                assert degrees == sum(min(i, width-1) for i in suffix)
                assert degrees >= (length//width)*width*(width-1)//2
                count += 1
                suffix = set().union(*(keys[i] for i in suffix))
    return count


class Jet:
    """a + u*eps + v*eta + w*eps*eta with eps^2 = eta^2 = 0."""

    def __init__(self, a=0, u=0, v=0, w=0):
        self.a, self.u, self.v, self.w = map(Q, (a, u, v, w))

    def __add__(x, y):
        return Jet(x.a+y.a, x.u+y.u, x.v+y.v, x.w+y.w)

    def __mul__(x, y):
        return Jet(x.a*y.a, x.a*y.u+x.u*y.a, x.a*y.v+x.v*y.a,
                   x.a*y.w+x.u*y.v+x.v*y.u+x.w*y.a)

    def inv(x):
        return Jet(1/x.a, -x.u/x.a**2, -x.v/x.a**2,
                   2*x.u*x.v/x.a**3 - x.w/x.a**2)


def step(x, t, causal):
    """One full rational residual update with the given formal weights."""
    out = []
    for i, row in enumerate(x):
        keys = range(i+1 if causal else len(x))
        scale = sum((t[i][j] for j in keys), Jet()).inv()
        out.append([a + scale*sum((t[i][j]*x[j][k] for j in keys), Jet())
                    for k, a in enumerate(row)])
    return out


def check_products(left, inner, right, layers, causal, seed):
    """Force different pairs of rectangular matrix factors in every layer."""
    rng = Random(seed)
    n = inner + 1 + left + right
    # B comes before A, so that every row of A can attend to all of B.
    B = range(inner+1, inner+1+right)
    A = range(inner+1+right, n)
    # The first inner rows are unit vectors and the next is minus their sum.
    x = [[Jet(int(i == k) - int(i == inner)) for k in range(inner)]
         for i in range(n)]

    for ell in range(layers):
        U = [[rng.randint(-5, 5) if i in A else 0 for k in range(inner)]
             for i in range(n)]
        V = [[rng.randint(-5, 5) if i in B else 0 for k in range(inner)]
             for i in range(n)]
        if ell == 0:
            for i in (*A, *B):
                x[i] = [Jet(0, u, v) for u, v in zip(U[i], V[i])]
        else:
            # Dense specialization at all ones. The causal variant uses
            # identity weights, a regular point of the rational formulas.
            # Both keep the reference diagonal equal to one.
            t = [[Jet(int(i == j or not causal)) for j in range(n)]
                 for i in range(n)]
            baseline = step(x, t, causal)
            # The response of row i to the edge (i,k) is the kth basis
            # vector divided by n (dense) or scaled by 2^(ell-1) (causal).
            gain = Q(2**(ell-1)) if causal else Q(1, n)
            for i in (*A, *B):
                for k, b in enumerate(baseline[i]):
                    t[i][k] = t[k][i] = Jet(t[i][k].a, (U[i][k]-b.u)/gain,
                                            (V[i][k]-b.v)/gain)
            x = step(x, t, causal)
        for i in (*A, *B):
            for k, z in enumerate(x[i]):
                assert (z.a, z.u, z.v) == (0, U[i][k], V[i][k])
        for i in A:
            for j in B:
                cross = sum((a*b).w - (a*a).w for a, b in zip(x[i], x[j]))
                expected = sum(u*v for u, v in zip(U[i], V[j]))
                assert cross == expected, (ell, i, j, cross, expected)
    return layers*left*right


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Please run without -O so that assertions are active.')
    for mask in (False, True):
        for size in range(2, 13):
            for single in (False, True):
                check_supports(size, mask, single)
        count = sum(check_products(*shape, mask, trial)
                    for shape in [(1, 1, 1, 3), (3, 2, 4, 5), (2, 4, 3, 4)]
                    for trial in range(5))
        print(('Causal' if mask else 'Dense') +
              f' passed 22 support ranks and {count} mixed coefficients.')
    print("Checked", sum(check_mask_formula(n) for n in range(2, 5)),
          "reflexive masks and", check_suffixes(), "window suffixes.")

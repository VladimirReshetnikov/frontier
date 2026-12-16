#!/usr/bin/env python3
"""Exact verification of the extremal construction for GL(4,2).
Requires Python 3 and SymPy. No floating-point arithmetic is used.
"""
from itertools import combinations
from math import lcm, comb
from fractions import Fraction
import sympy as sp


def gb(n, k, q):
    if not 0 <= k <= n:
        return 0
    p = Fraction(1)
    for i in range(k):
        p *= Fraction(q**(n-i)-1, q**(k-i)-1)
    assert p.denominator == 1
    return p.numerator


def subspaces_2_4():
    # Nonzero vectors of a binary 2-space are a,b,a+b.
    return sorted({tuple(sorted((a, b, a ^ b)))
                   for a, b in combinations(range(1, 16), 2)})


def span(cols):
    out = [0]
    for c in cols:
        out += [x ^ c for x in out]
    return out


def transformations():
    def extend(cols):
        if len(cols) == 4:
            yield span(cols)  # indexed by the binary expansion of a vector
            return
        forbidden = set(span(cols))
        for c in range(1, 16):
            if c not in forbidden:
                yield from extend(cols + [c])
    yield from extend([])


def main():
    q, n, m = 2, 4, 2
    spaces = subspaces_2_4()
    N = len(spaces)
    assert N == gb(n, m, q) == 35
    lookup = {s: i for i, s in enumerate(spaces)}
    I = sp.Matrix([[int(a in s) for s in spaces] for a in range(1, 16)])
    assert I.rank() == 15
    E = sp.eye(N) - I.T * (I * I.T).inv() * I
    assert E * E == E and E.T == E and I * E == sp.zeros(15, N)
    indices = list(E.rref()[1])
    d = len(indices)
    assert d == gb(n,m,q)-gb(n,m-1,q) == 20
    F = E[:, indices]
    H = F.T * F
    V = F * H.inv()  # columns are the dual basis in the harmonic space
    B = V * V.T
    assert F.T * B * F == sp.eye(d)
    assert E * B == B and B * E == B
    trB = sp.trace(B)
    eta = 1 / (2*d*trB)
    scale = lcm(*(int(x.q) for x in B))
    Bi = [[int(B[i,j]*scale) for j in range(N)] for i in range(N)]
    tr = sum(Bi[i][i] for i in range(N))
    raw = [[0]*N for _ in range(N)]
    total = 0
    numg = 0
    low, high = None, None
    for tab in transformations():
        perm = [lookup[tuple(sorted(tab[x] for x in s))] for s in spaces]
        # density numerator, divided by 2*tr. B symmetric, so inverse optional.
        numerator = 2*tr + sum(Bi[i][perm[i]] for i in range(N))
        assert tr <= numerator <= 3*tr
        low = numerator if low is None else min(low, numerator)
        high = numerator if high is None else max(high, numerator)
        numg += 1
        total += numerator
        for i,j in enumerate(perm):
            raw[j][i] += numerator
    assert numg == 20160 and total == numg*2*tr
    T = sp.Matrix(raw)/total
    J = sp.ones(N,N)/N
    assert T == J + eta*B
    assert I*T == I*J  # every fixed line containment test, every starting plane
    assert T == T.T
    # Exact intersection dimension of two binary planes.
    dims = [[{0:0,1:1,3:2}[len(set(a)&set(b))] for b in spaces] for a in spaces]
    uniform = [sp.Rational(q**((m-t)**2)*gb(m,t,q)*gb(n-m,m-t,q),N)
               for t in range(m+1)]
    shift = [(-1)**(m-t)*q**comb(m-t,2)*gb(m,t,q) for t in range(m+1)]
    assert shift == [2,-3,1]
    for i in indices:
        for j in indices:
            hist = [sum(T[z,i] for z in range(N) if dims[z][j]==t)
                    for t in range(m+1)]
            assert hist == [uniform[t] + (eta*shift[t] if i==j else 0)
                            for t in range(m+1)]
    # Verify q-binomial inversion identity for a range of dimensions.
    cases = 0
    for q0 in (2,3,4,5,7):
        for m0 in range(1,13):
            for k in range(m0+1):
                lhs = sum(gb(t,k,q0)*(-1)**(m0-t)*q0**comb(m0-t,2)*gb(m0,t,q0)
                          for t in range(k,m0+1))
                assert lhs == int(k==m0)
                cases += 1
    print('GL(4,2) group size:',numg)
    print('Grassmannian size:',N,'top harmonic dimension:',d)
    print('Selected plane indices (zero-based):',indices)
    print('Selected planes (nonzero vectors as binary integers):')
    print([spaces[i] for i in indices])
    print('trace(B):',trB,'eta:',eta)
    print('Density min/max relative to Haar:',Fraction(low,2*tr),Fraction(high,2*tr))
    print('Haar nullity law t=0,1,2:',uniform)
    print('Biased diagonal nullity law:',[uniform[t]+eta*shift[t] for t in range(3)])
    print('Verified all 400 ordered selected-pair nullity laws, all 525 line containment tests,')
    print('all 1225 entries of the exact transition matrix, and',cases,'q-binomial identities.')
    print('PASS')

if __name__ == '__main__':
    main()

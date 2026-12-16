#!/usr/bin/env python3
"""Exhaustive degree-two tests for the nonunit-ratio progression problem.

Python 3 standard library only. The vertex set consists of polynomials of
degree at most two having nonzero reduction. To enumerate ALL relevant
ratios, including ones of unexpectedly large degree, use f z = y^2 and
the fact that every possible start f is a polynomial unit.
"""

from itertools import product
from functools import lru_cache


class Ring:
    def __init__(self, name, order, residue, add, mul):
        self.name = name
        self.elements = tuple(range(order))
        self.q = residue
        self.radical = {a for a in self.elements if a % residue == 0}
        self.units = set(self.elements) - self.radical
        self.add = [[add(a,b) for b in self.elements] for a in self.elements]
        self.mul = [[mul(a,b) for b in self.elements] for a in self.elements]
        self.negative = [next(b for b in self.elements if self.add[a][b] == 0)
                         for a in self.elements]
        self.inverse = {a: next(b for b in self.units if self.mul[a][b] == 1)
                        for a in self.units}

    def evaluate(self, y, f):
        """Return the coefficients of z of degree <=2 with f*z=y*y, if any."""
        add, mul = self.add, self.mul
        y2 = [0]*5
        for i in range(3):
            for j in range(3):
                y2[i+j] = add[y2[i+j]][mul[y[i]][y[j]]]
        z = []
        for k in range(5):
            v = y2[k]
            for i in range(1,3):
                if 0 <= k-i < len(z):
                    v = add[v][self.negative[mul[f[i]][z[k-i]]]]
            if k < 3:
                z.append(mul[self.inverse[f[0]]][v])
            elif v:
                return None
        return tuple(z)


def integers(modulus, prime):
    return Ring('Z/' + str(modulus), modulus, prime,
                lambda a,b: (a+b)%modulus, lambda a,b: (a*b)%modulus)


def binary_truncation(exponent):
    order = 1 << exponent
    def mul(a,b):
        result = 0
        while b:
            if b & 1:
                result ^= a
            a <<= 1
            b >>= 1
        return result % order
    return Ring('F2[e]/e^' + str(exponent), order, 2,
                lambda a,b: a^b, mul)


def cutoff_graph(ring):
    levels = [[], [], []]
    for f in product(ring.elements, repeat=3):
        degree = max((i for i in range(3) if f[i] in ring.units), default=-1)
        if degree >= 0:
            levels[degree].append(f)
    vertices = set().union(*levels)
    edges = []
    for f in levels[0]:
        for y in levels[1]:
            z = ring.evaluate(y,f)
            if z is not None:
                assert z in vertices and z[2] in ring.units
                edges.append((f,y,z))
    old = {v for v in vertices if v[2] == 0}
    return vertices, edges, old


def independence_number(vertices, edges, mandatory=frozenset()):
    """Exact by branching on a single uncovered triple to be hit."""
    edges = tuple(frozenset(e) - mandatory for e in edges)
    assert all(edges)
    @lru_cache(None)
    def cover(remaining):
        if not remaining:
            return 0
        edge = min((edges[i] for i in remaining), key=len)
        return 1 + min(cover(tuple(i for i in remaining if v not in edges[i]))
                       for v in edge)
    return len(vertices) - cover(tuple(range(len(edges))))


def main():
    test_rings = [integers(2,2), integers(3,3), integers(4,2),
                  binary_truncation(2), integers(8,2),
                  binary_truncation(3), integers(9,3)]
    print('ring             vertices  triples  starts  forced ends')
    for ring in test_rings:
        V, E, old = cutoff_graph(ring)
        starts = {f for f,_,_ in E}
        forced = {z for f,y,z in E if f in old and y in old}
        assert not any(f in old and y in old and z in old for f,y,z in E)
        cvalues = {(ring.add[c][c],ring.mul[c][c]) for c in ring.radical}
        assert len(starts) == len(ring.units) * len(cvalues)
        assert len(forced) == ring.q * len(starts)
        # Independently certify the ordinary optimum by a packing.
        # Representatives c give starts and ends with different squares.
        pairs = {}
        for c in sorted(ring.radical):
            pairs.setdefault((ring.add[c][c], ring.mul[c][c]), c)
        packing = set()
        edges = set(E)
        for w in ring.units:
            times_w = ring.mul[w]
            for (twice_c, square_c), c in pairs.items():
                f = (w, times_w[twice_c], times_w[square_c])
                middle = (times_w[ring.negative[c]],
                          times_w[ring.add[1][ring.negative[square_c]]],
                          times_w[c])
                end = (times_w[square_c], times_w[ring.negative[twice_c]], w)
                assert (f, middle, end) in edges
                assert not packing.intersection((f, middle, end))
                packing.update((f, middle, end))
        assert len(packing) == 3 * len(starts)
        print(f'{ring.name:16} {len(V):8} {len(E):8} {len(starts):7} {len(forced):12}')
        if len(ring.radical) == 1:
            optimal = independence_number(V,E)
            preserving = independence_number(V,E,frozenset(old))
            assert optimal == len(V)-len(starts)
            assert preserving == len(V)-len(forced)
            print(f'  optimum {optimal}; retaining all {len(old)} old vertices gives {preserving}')
    # The second binary field has old width zero and new width one.
    # It can only have ratio 1 on a triple with all residues nonzero.
    V,E,old = cutoff_graph(integers(2,2))
    Y = {(1,0),(0,1),(1,1)}
    Yold = {(1,0)}
    Vprod = set(product(V,Y))
    Eprod = [tuple((v,t) for v in e) for e in E for t in Y]
    oldprod = frozenset(product(old,Yold))
    optimal = independence_number(Vprod,Eprod)
    preserving = independence_number(Vprod,Eprod,oldprod)
    assert (len(Vprod),len(oldprod),optimal,preserving) == (21,3,18,17)
    print(f'F2 x F2: {len(Vprod)} vertices, optimum {optimal}; retaining old gives {preserving}')


if __name__ == '__main__':
    main()

#!/usr/bin/env python3
"""Finite sanity checks. Requires Python 3.9+, numpy and sympy.
Not a proof of GRH or the asymptotic graph theorems.
"""
import json
import math
from pathlib import Path
from collections import Counter
import numpy as np
import sympy as sp


def coordinates(q):
    """CRT cyclic coordinates of every unit, with no discrete-log oracle."""
    maps, shape = [], []
    for p, a in sorted(sp.factorint(q).items()):
        p, a = int(p), int(a)
        m = p**a
        if m == 2:
            maps.append((m, {1: ()}))
        elif p == 2 and a >= 3:
            order = 2**(a-2)
            local = {}
            for j in range(order):
                g = pow(5, j, m)
                local[g] = (0,j)
                local[(-g)%m] = (1,j)
            shape.extend((2,order))
            maps.append((m,local))
        else:
            order = int(sp.totient(m))
            g = int(sp.primitive_root(m))
            maps.append((m,{pow(g,j,m):(j,) for j in range(order)}))
            shape.append(order)
    def coord(x):
        return tuple(i for m, local in maps for i in local[x%m])
    return tuple(shape), coord


def check_graph(q, primes, X):
    assert q > X*X and all(1 < p <= X and sp.isprime(p) for p in primes)
    assert len(primes) == len(set(primes))
    used = [p for p in primes if math.gcd(p,q)==1]
    steps = set(used) | {pow(p,-1,q) for p in used}
    d = 2*len(used)
    assert len(steps)==d and 1 not in steps
    shape, coord = coordinates(q)
    n = int(sp.totient(q))
    assert math.prod(shape)==n
    units = [x for x in range(1,q) if math.gcd(x,q)==1]
    assert len({coord(x) for x in units})==n
    arr = np.zeros(shape)
    for step in steps:
        arr[coord(step)] += 1
    eig = np.fft.fftn(arr)
    assert np.max(np.abs(eig.imag)) < 1e-8
    vals = eig.real.ravel()
    assert abs(vals[0]-d)<1e-8
    ratio = float(np.max(np.abs(vals[1:]))/d)
    # Select a nontrivial quadratic character using an even cyclic factor.
    j = next(j for j,m in enumerate(shape) if m%2==0)
    chi = lambda x: (-1)**coord(x)[j]
    assert sum(chi(x) for x in units)==0
    negative = [p for p in used if chi(p)==-1]
    cross = 2*len(negative)
    assert abs(cross/d - 0.5) <= ratio/2 + 1e-10
    # Check every step obeys the quadratic cut rule; test every vertex on small q.
    for x in units if q < 100 else units[:100]:
        assert sum(chi((x*s)%q)!=chi(x) for s in steps)==cross
    if q<100:
        # Independently compare dense adjacency eigenvalues with FFT.
        M=np.array([[int((y*pow(x,-1,q))%q in steps) for y in units] for x in units])
        assert np.allclose(np.linalg.eigvalsh(M), np.sort(vals), atol=1e-8)
    return dict(q=q,n=n,degree=d,removed_dividing_q=sorted(set(primes)-set(used)),
                spectral_ratio=round(ratio,9),quadratic_cut_degree=cross,
                quadratic_cut_fraction=round(cross/d,9))


def verify_cycle(q, primes, cycle, ban=(), adjacent_distinct=False):
    units={x for x in range(1,q) if math.gcd(x,q)==1}
    assert len(cycle)==len(units) and set(cycle)==units
    table={}
    for p in primes:
        if p not in ban and math.gcd(p,q)==1:
            for s in (p,pow(p,-1,q)):
                assert s not in table
                table[s]=p
    labels=[table[(y*pow(x,-1,q))%q] for x,y in zip(cycle,cycle[1:]+cycle[:1])]
    if adjacent_distinct:
        assert all(a!=b for a,b in zip(labels,labels[1:]+labels[:1]))
    edges={tuple(sorted((x,y))) for x,y in zip(cycle,cycle[1:]+cycle[:1])}
    assert len(edges)==len(cycle)
    return edges,dict(sorted(Counter(labels).items()))


def main():
    pool=list(map(int,sp.primerange(101,201)))
    tests=[check_graph(q,pool,200) for q in [40009,40320,40501,40003]]
    tests.append(check_graph(53,[2,3,5,7],7))
    # Exact edge-disjoint cycles using the distinct primitive roots 2,3,5.
    cycles=[[pow(p,i,53) for i in range(52)] for p in [2,3,5]]
    edge_sets=[verify_cycle(53,[2,3,5,7],c)[0] for c in cycles]
    assert all(not a&b for i,a in enumerate(edge_sets) for b in edge_sets[i+1:])
    cert=json.loads((Path(__file__).parent/'cycle_certificate.json').read_text())
    _,counts=verify_cycle(53,[2,3,5,7],cert['cycle'],ban=[7],adjacent_distinct=True)
    print(json.dumps({'spectral_checks':tests,'three_edge_disjoint_tours_mod_53':True,
        'fault_and_adjacent_label_certificate_mod_53':{'verified':True,'label_counts':counts},
        'scope':'finite arithmetic checks; no asymptotic or formal verification claim'},indent=2))

if __name__=='__main__': main()

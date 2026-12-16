#!/usr/bin/env python3
"""Exact arithmetic regression tests for paper.tex (no external dependencies)."""
from collections import Counter
from fractions import Fraction as F
from itertools import product, combinations_with_replacement, combinations
from math import lcm
import json


def spectrum(perm, phases, modulus):
    """Histogram of eigenvalues zeta_modulus^j of a monomial matrix.

    Column x maps to zeta^phases[x] times basis vector perm[x].
    All test cycles have their full eigenvalue set in the chosen modulus.
    """
    seen = set()
    hist = Counter()
    for x in range(len(perm)):
        if x in seen:
            continue
        y, length, total = x, 0, 0
        while y not in seen:
            seen.add(y)
            length += 1
            total += phases[y]
            y = perm[y]
        assert y == x
        roots = [j for j in range(modulus) if (length*j-total) % modulus == 0]
        assert len(roots) == length
        hist.update(roots)
    assert sum(hist.values()) == len(perm)
    return tuple(hist[j] for j in range(modulus))


def shifted(hist, shift):
    return tuple(hist[(j-shift) % len(hist)] for j in range(len(hist)))


def pauli(a):
    n = 2**a
    group_order = 4*n*n
    disagree = trace_disagree = e2 = e4 = norm = 0
    for b,c,t,e in product(range(n), range(n), range(2), range(2)):
        perm = [x ^ b for x in range(n)]
        phases = [2*((t+(c & x).bit_count()) % 2) for x in range(n)]
        h = spectrum(perm, phases, 4)
        h2 = shifted(h, 2*e)
        d = h != h2
        # Gaussian-integer trace, represented by real and imaginary parts.
        r,i = h[0]-h[2],h[1]-h[3]
        r2,i2 = h2[0]-h2[2],h2[1]-h2[3]
        sq = (r-r2)**2+(i-i2)**2
        assert d == (b == c == 0 and e == 1)
        disagree += d
        trace_disagree += sq != 0
        e2 += sq
        e4 += sq*sq
        norm += r*r+i*i
    assert F(disagree,group_order) == F(1,2*n*n)
    assert disagree == trace_disagree
    assert F(e2,group_order) == 2
    assert F(e4,group_order) == 8*n*n
    assert F(norm,group_order) == 1
    return dict(degree=n, order=group_order, disagreement=disagree, trace_disagreement=trace_disagree,
                density=str(F(disagree,group_order)), E=str(F(e2,group_order)), J=str(F(e4,group_order)))


def odd_heisenberg(p):
    # Dimension p; central sign twist. Spectrum roots lie in mu_(2p).
    # Off scalar matrices, each pth root occurs exactly once.
    group_order = 2*p**3
    disagree = trace_disagree = e2 = e4 = norm = 0
    for b,c,t,e in product(range(p),range(p),range(p),range(2)):
        h = spectrum([(x+b)%p for x in range(p)], [2*((t+c*x)%p) for x in range(p)], 2*p)
        h2 = shifted(h,p*e)
        d = h != h2
        scalar = b == c == 0
        # The trace off scalar matrices vanishes by the exact root histogram.
        if not scalar:
            assert h == tuple(1 if i%2 == 0 else 0 for i in range(2*p))
        else:
            assert h[2*t] == p
        sq = 4*p*p if scalar and e else 0
        disagree += d
        trace_disagree += sq != 0
        e2 += sq
        e4 += sq*sq
        norm += p*p if scalar else 0
    assert F(disagree,group_order) == F(1,2)
    assert F(trace_disagree,group_order) == F(1,2*p*p)
    assert F(e2,group_order) == 2 and F(e4,group_order) == 8*p*p
    assert F(norm,group_order) == 1
    return dict(degree=p,order=group_order,complete_density=str(F(disagree,group_order)),
                trace_density=str(F(trace_disagree,group_order)))


def abelian(mods, k):
    elems = list(product(*(range(d) for d in mods)))
    N = len(elems)
    L = lcm(*mods)
    zero = (0,)*len(mods)
    index = {v:i for i,v in enumerate(elems)}
    def sub(a,b): return tuple((x-y)%m for x,y,m in zip(a,b,mods))
    def add(a,b): return tuple((x+y)%m for x,y,m in zip(a,b,mods))
    subtable = [[index[sub(a,b)] for b in elems] for a in elems]
    exponents = [[sum(x*y*(L//m) for x,y,m in zip(a,b,mods)) % L for a in elems] for b in elems]
    packets = list(combinations_with_replacement(range(N),k))
    def hist(p):
        return tuple(tuple(row.count(j) for j in range(L)) for row in
                     ([exps[i] for i in p] for exps in exponents))
    signatures = [hist(p) for p in packets]
    counts = [Counter(p) for p in packets]
    def coset_predicate(a,b):
        if len(set(a)) != k or len(set(b)) != k or k & (k-1): return False
        theta=elems[a[0]]
        U={sub(elems[i],theta) for i in a}
        if any(add(x,y) not in U for x in U for y in U): return False
        return any(psi != zero and add(psi,psi)==zero and psi not in U and
                   {index[add(add(theta,psi),u)] for u in U}==set(b) for psi in elems)
    checked=extremal=0; minimum=F(1); min_nonext=None
    for ia,ib in combinations(range(len(packets)),2):
        A,B=packets[ia],packets[ib]
        delta=F(sum(x!=y for x,y in zip(signatures[ia],signatures[ib])),N)
        minimum=min(minimum,delta)
        assert delta>=F(1,2*k)
        is_ext=delta==F(1,2*k)
        assert is_ext == coset_predicate(A,B)
        c={i:counts[ia][i]-counts[ib][i] for i in set(A+B)}
        c={i:v for i,v in c.items() if v}
        m=sum(v for v in c.values() if v>0)
        E=sum(v*v for v in c.values())
        corr=Counter()
        for i,x in c.items():
            for j,y in c.items(): corr[subtable[i][j]]+=x*y
        J=sum(v*v for v in corr.values())
        assert E>=2*m and J<=4*m*m*E and E*E<=delta*J
        u=F(E,4*m*m)
        if is_ext:
            extremal+=1
        else:
            assert delta>=F(4*k*k,8*k**3-1)
            min_nonext=delta if min_nonext is None else min(min_nonext,delta)
            if m<k or E>2*k: witness=u
            elif J<8*k**3: witness=2*u-F(J,16*k**4)
            else: witness=F(1,k)
            assert F(1,2*k)+F(1,16*k**4)<=witness<=delta
        checked+=1
    return dict(group=list(mods),degree=k,packets=len(packets),pairs=checked,extremal_pairs=extremal,
                minimum=str(minimum),min_nonext=None if min_nonext is None else str(min_nonext))


def main():
    for n in range(1,1001):
        assert F(1,2*n*n)<F(4,8*n*n-1)<=F(3,4*n*n)
        assert F(4,8*n*n-1)<=F(1,n*n)
        assert F(4*n*n,8*n**3-1)>F(1,2*n)+F(1,16*n**4)
        assert F(4*n*n,8*n**3-1)<=F(2*n+1,4*n*n)
        if n>1: assert F(4*n*n,8*n**3-1)<=F(1,2*(n-1))
    results={"dyadic_examples":[pauli(a) for a in range(5)],
             "odd_trace_extremal_examples":[odd_heisenberg(p) for p in (3,5,7)],
             "abelian_exhaustive":[abelian(mods,k) for mods,ks in [((2,),range(1,4)),((3,),range(1,4)),((4,),range(1,5)),((2,2),range(1,5)),((2,3),range(1,4)),((4,2),range(1,5)),((2,2,2),range(1,5))] for k in ks],
             "rational_inequalities_checked_through_degree":1000}
    results['abelian_pairs_checked']=sum(x['pairs'] for x in results['abelian_exhaustive'])
    print(json.dumps(results,indent=2))

if __name__=='__main__': main()

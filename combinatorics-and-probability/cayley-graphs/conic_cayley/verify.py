#!/usr/bin/env python3
"""Exact finite-field verification of the conic construction and ternary census.
No floating point, dependencies, or external data. Run with Python 3.9+.
"""
from collections import Counter
from itertools import combinations, product
from math import gcd, factorial, isqrt
import csv
from pathlib import Path
import random

ROOT = Path(__file__).resolve().parent

def chi_table(p):
    squares = {i*i % p for i in range(1,p)}
    return [0] + [1 if x in squares else -1 for x in range(1,p)]

def points(p, d=3):
    # unique representative with first nonzero coordinate 1
    return [ (0,)*i + (1,) + tail for i in range(d) for tail in product(range(p), repeat=d-i-1) ]

def dot(u,v,p):
    return sum(a*b for a,b in zip(u,v)) % p

def det3(a,b,c):
    return a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])

def conic(p):
    return [(1,t,t*t%p) for t in range(p)] + [(0,0,1)]

def spectrum(p, support, signs=None):
    c=chi_table(p)
    if signs is None: signs=[1]*len(support)
    return [(y,sum(s*c[dot(y,v,p)] for s,v in zip(signs,support))) for y in points(p,len(support[0]))]

def verify_conic(p, support, canonical=False):
    assert len(support)==p+1
    assert any(det3(*abc)%p for abc in combinations(support,3))
    hist=Counter()
    for y,t in spectrum(p,support):
        s=sum(dot(y,v,p)==0 for v in support)
        assert s in (0,1,2)
        assert abs(t)==(p if s==1 else 0)
        if canonical:
            a,b,c=y
            expected= p*chi_table(p)[c] if c and (b*b-4*a*c)%p==0 else (p*chi_table(p)[a] if not b and not c else 0)
            assert t==expected
        hist[t]+=1
    assert hist[0]==p*p and hist[p]+hist[-p]==p+1
    # Actual character spectrum expands each nonzero projective row into (p-1)/2 of either sign.
    return p, len(support)*(p-1)//2, (p+1)*(p-1)//2, p**3-p*p+1, 2*p*p*(p**3-1)

def census_three():
    p=3; ps=points(p); chars=chi_table(p)
    C=[[chars[dot(y,v,p)] for v in ps] for y in ps]
    counts=Counter(); supports=Counter()
    for m in range(1,5):
        for I in combinations(range(len(ps)),m):
            connected=any(det3(*(ps[i] for i in abc))%p for abc in combinations(I,3))
            for signs in product((-1,1),repeat=m):
                vals=[sum(s*row[i] for s,i in zip(signs,I)) for row in C]
                if any(t%p for t in vals): continue
                g=0
                for t in vals: g=gcd(g,t)
                if g!=p: continue
                counts[m,connected]+=1
                if connected and m==4:
                    assert all(det3(*(ps[i] for i in abc))%p for abc in combinations(I,3))
                    supports[I]+=1
    assert counts[3,True]==0 and counts[4,True]==468
    assert len(supports)==234 and set(supports.values())=={2}
    return counts

def verify_ternary_rank(d):
    p=3
    support=[tuple(int(j==i) for j in range(d)) for i in range(d)]+[(2,)*d]
    vals=[t for y,t in spectrum(p,support)]
    assert all(t%3==0 for t in vals)
    g=0
    for t in vals: g=gcd(g,t)
    assert g==3
    gl=1
    for i in range(d): gl*=3**d-3**i
    assert gl%factorial(d+1)==0
    return gl//factorial(d+1)

def main():
    rng=random.Random(20261205)
    rows=[]
    primes=[p for p in range(3,108,4) if all(p%d for d in range(2,isqrt(p)+1))]
    for p in primes:
        v=conic(p)
        rows.append(verify_conic(p,v,True))
        # A few noncanonical supports, transported with their natural orientations.
        for _ in range(3 if p<=31 else 1):
            while True:
                A=[tuple(rng.randrange(p) for _ in range(3)) for _ in range(3)]
                if det3(*A)%p: break
            verify_conic(p,[tuple(dot(row,x,p) for row in A) for x in v])
    with (ROOT/'conic_checks.csv').open('w',newline='') as f:
        w=csv.writer(f); w.writerow(['p','minimum_outdegree','each_nonzero_eigenvalue_multiplicity','zero_multiplicity','labelled_minimizers_formula']);w.writerows(rows)
    counts=census_three()
    print('Conic construction and transformed copies verified for p =',primes)
    print('p=3 exhaustive census (support size, connected, exact spacing p*tau):')
    for m in range(1,5):
        print(m, 'disconnected:',counts[m,False], 'connected:',counts[m,True])
    print('p=3 connected minimizers: 468 = 2 orientations on each of 234 supports')
    for d in range(2,9):
        print('ternary rank',d,'explicit simplex checked; labelled count formula:',verify_ternary_rank(d))
    print('ALL CHECKS PASSED')

if __name__=='__main__': main()

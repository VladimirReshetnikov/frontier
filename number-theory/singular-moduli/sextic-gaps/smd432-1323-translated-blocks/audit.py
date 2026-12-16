#!/usr/bin/env python3
"""Independently verify the cubic, Hensel residues and finite fallbacks."""
import json
from math import isqrt
from pathlib import Path

root = Path(__file__).resolve().parent
lines = [json.loads(x) for x in (root/'results.jsonl').read_text().splitlines()]
poly = {int(d): list(map(int,c)) for d,c in json.loads((root/'class-polynomials.json').read_text()).items()}
f = [tuple(map(int,c)) for c in lines[0]['monicCubicNumerator']]
g = [(a,-b) for a,b in f]
p0, p1 = [0]*7,[0]*7
for i,(a,b) in enumerate(f):
    for j,(c,d) in enumerate(g):
        p0[i+j] += a*c+3*b*d
        p1[i+j] += a*d+b*c
assert p0 == [4*a for a in poly[432]] and not any(p1)
print('Verified the exact quadratic-field cubic product.')

def powers(h, m, stop):
    a = [1,0,0,0,0,0]
    out = [tuple(a)]
    for _ in range(stop):
        a = [(b-a[-1]*c)%m for b,c in zip([0]+a[:-1],h)]
        out.append(tuple(a))
    return out

def rank6(b, m):
    a = [list(x) for x in b]
    for i in range(6):
        j = next((j for j in range(i,6) if a[j][i]%m),None)
        if j is None:
            return False
        a[i],a[j] = a[j],a[i]
        for j in range(i+1,6):
            c = a[j][i]*pow(a[i][i],-1,m)%m
            for k in range(i+1,6):
                a[j][k] = (a[j][k]-c*a[i][k])%m
    return True

primes = (1000003,1000033)
assert all(all(p%q for q in range(2,isqrt(p)+1)) for p in primes)
data = lines[-1]['result']
bad, samples = data['fallback'], data['samples']
assert len(bad) == len({tuple(x) for x in bad}) == 570
assert len(samples) == 119
up = max(max(e) for e in bad+samples)
v,w = [powers(poly[1323],p,up) for p in primes]
for e in bad:
    assert not rank6([v[i] for i in e],primes[0])
    assert rank6([w[i] for i in e],primes[1])
for e in samples:
    assert rank6([v[i] for i in e],primes[0]) or rank6([w[i] for i in e],primes[1])
print(f'Verified {len(bad)*2+len(samples):,} finite conditions with modular Gaussian rank.')

def determinant_integer_mod(columns, mod):
    # Integer Bareiss elimination on modularly reduced columns.
    a = [list(x) for x in columns]
    prev, sign = 1,1
    for k in range(5):
        pivot_row = next((j for j in range(k,6) if a[j][k]),None)
        if pivot_row is None:
            return 0
        if pivot_row != k:
            a[k],a[pivot_row] = a[pivot_row],a[k]
            sign = -sign
        pivot = a[k][k]
        for i in range(k+1,6):
            for j in range(k+1,6):
                a[i][j] = (a[i][j]*pivot - a[i][k]*a[k][j])//prev
            a[i][k] = 0
        prev = pivot
    return sign*a[-1][-1]%mod

def det_for_shape(d, e, prec):
    m = 3**prec
    h = [c//3**(6-i)*pow(2**(6-i),-1,m)%m for i,c in enumerate(poly[d])]
    def mul(a,b):
        z = [0]*11
        for i,x in enumerate(a):
            for j,y in enumerate(b):
                z[i+j] += x*y
        for j in range(10,5,-1):
            for i,c in enumerate(h[:-1]):
                z[j-6+i] -= c*z[j]
        return tuple(x%m for x in z[:6])
    def at(n):
        a,b = (1,0,0,0,0,0),(0,1,0,0,0,0)
        while n:
            if n&1:
                a = mul(a,b)
            b=mul(b,b)
            n//=2
        return a
    return determinant_integer_mod([at(n) for n in e],m)

def value(d, exponents):
    # Translate the missing phase to zero and preserve the within-phase order.
    missing = next(r for r in range(3) if all(n%3!=r for n in exponents))
    ns = [n-missing for n in exponents]
    groups = [[n for n in ns if n%3==r] for r in (1,2)]
    v=3**7
    for group in groups:
        for j,b in enumerate(group):
            for a in group[:j]:
                v *= (b-a)//3
    assert v
    p=1
    while v%(p*3)==0:
        p*=3
    m=3**22
    raw = det_for_shape(d,sum(groups,[]),22+(p.bit_length()))
    assert raw%p==0
    return 4*(raw//p)*pow(v//p,-1,m)%m

for row in lines[1:3]:
    d=row['d']
    wit=row['proofOfThreeLocalRoots']
    for i,u in enumerate(map(int,row['deepRootDigits']['roots'])):
        lo=wit['low']
        hi=wit['shifted']
        n=lo+[x+3*u for x in hi]
        assert value(d,n)%3**(20+(i!=0))==0
print('Verified six 20-digit root residues with independent Bareiss determinants.')

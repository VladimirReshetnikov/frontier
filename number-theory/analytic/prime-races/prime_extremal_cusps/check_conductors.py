#!/usr/bin/env python3
"""Exact finite verification of the conductor Fourier coefficient.

Enumerate all Dirichlet characters of each q using CRT and explicit generators,
compute each local conductor by checking triviality on reduction kernels, and
reduce sums of roots of unity modulo cyclotomic polynomials over Z. No floating
point comparison, and no use of the filtration formula to compute conductors.
Requires Python 3.9+ and SymPy (tested with 1.14.0).
"""
import argparse
from functools import lru_cache
from fractions import Fraction
from itertools import product
from math import gcd, lcm
import sympy as sp

X = sp.Symbol('x')

@lru_cache(None)
def cyclo_coeffs(n):
    return tuple(map(int, sp.Poly(sp.cyclotomic_poly(n, X), X).all_coeffs()[::-1]))


def vanishes_at_root(coeffs, n):
    """Whether an integer polynomial vanishes at a primitive nth root."""
    f = list(coeffs)
    g = cyclo_coeffs(n)
    d = len(g)-1
    for j in range(len(f)-1, d-1, -1):
        c = f[j]
        if c:
            for k, b in enumerate(g):
                f[j-d+k] -= c*b
    return not any(f)


@lru_cache(None)
def local_group(p, e):
    m = p**e
    units = [a for a in range(m) if gcd(a,m)==1]
    if p != 2:
        g = int(sp.primitive_root(m))
        gens, orders = (g,), (len(units),)
    elif e == 1:
        gens, orders = (), ()
    elif e == 2:
        gens, orders = (3,), (2,)
    else:
        gens, orders = (m-1,5), (2,2**(e-2))
    coords = {}
    for ix in product(*(range(o) for o in orders)):
        a = 1
        for g, j in zip(gens, ix):
            a = a*pow(g,j,m)%m
        assert a not in coords
        coords[a] = ix
    assert set(coords)==set(units)
    L = lcm(*orders) if orders else 1
    chars = []
    for lam in product(*(range(o) for o in orders)):
        phases = {a: sum(v*j*(L//o) for v,j,o in zip(lam,ix,orders))%L
                  for a,ix in coords.items()}
        # Direct kernel test, independent of the conductor Fourier formula.
        k = next(j for j in range(e+1)
                 if all(phases[a]==0 for a in units if (a-1)%(p**j)==0))
        chars.append((k,phases))
    assert len(chars)==len(units)
    return m,L,tuple(chars)


def expected_numerator(q, a, p, e, factors, phi):
    """phi(q) times the coefficient of log p in the closed form."""
    active = [l for l,k in factors if (a-1)%(l**k)]
    if not active:
        ans = Fraction(phi)*(e-Fraction(1,p-1))
        assert ans.denominator==1
        return ans.numerator
    if active != [p]:
        return 0
    r=0
    while (a-1)%(p**(r+1))==0:
        r+=1
    assert r<e
    phip = (p-1)*p**(e-1)
    ans = -Fraction(phi*p**r,phip)
    assert ans.denominator==1
    return ans.numerator


def verify_q(q):
    if q==1:
        return 1,0
    factors = [(int(p),int(e)) for p,e in sp.factorint(q).items()]
    local = [local_group(p,e) for p,e in factors]
    L = lcm(*(g[1] for g in local))
    chars = list(product(*(g[2] for g in local)))
    units = [a for a in range(1,q) if gcd(a,q)==1]
    phi = len(units)
    assert len(chars)==phi
    checks=0
    for a in units:
        coeff = [[0]*L for _ in factors]
        orth = [0]*L
        for ch in chars:
            phase = -sum(d[1][a%m]*(L//localL)
                         for d,(m,localL,_) in zip(ch,local))%L
            orth[phase]+=1
            for j,(k,_) in enumerate(ch):
                coeff[j][phase]+=k
        orth[0]-=phi*(a==1)
        assert vanishes_at_root(orth,L), ('orth',q,a)
        for j,(p,e) in enumerate(factors):
            coeff[j][0]-=expected_numerator(q,a,p,e,factors,phi)
            assert vanishes_at_root(coeff[j],L), ('conductor',q,a,p)
            checks+=1
    return phi,checks


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--max-q', type=int, default=150)
    args=ap.parse_args()
    units=checks=0
    for q in range(1,args.max_q+1):
        u,c=verify_q(q); units+=u; checks+=c
    print(f'PASS: all q from 1 to {args.max_q}; {units} reduced classes; '
          f'{checks} exact conductor-coefficient identities.')
    print('Character values checked as integer polynomials modulo cyclotomic polynomials.')
    print('Example q=45 (upward symmetric cusp slope):')
    for a in (11,31,19,2):
        factors=[(3,2),(5,1)]; phi=24
        result=[(-Fraction(expected_numerator(45,a,p,e,factors,phi),2*phi),p)
                for p,e in factors]
        print(a, ' + '.join(f'{v} * log({p})' for v,p in result if v) or '0')
    print('Only finite arithmetic identities are tested; no analytic or GRH verification.')

if __name__=='__main__':
    main()

#!/usr/bin/env python3
"""Exact finite Fourier checks for the conductor cusp (requires SymPy).
No L-function approximations, floats, or assumptions about zeros are used.
"""
from itertools import product
from math import gcd, lcm
from fractions import Fraction
import sympy as sp
from sympy.ntheory import primitive_root

X = sp.Symbol('X')


def unit_coordinates(p, e):
    """Return invariant-factor orders and discrete-log table for U(p**e)."""
    m = p**e
    if p != 2:
        g = int(primitive_root(m))
        d = int(sp.totient(m))
        return [d], {pow(g, k, m): (k,) for k in range(d)}
    if e == 1:
        return [], {1: ()}
    if e == 2:
        return [2], {1: (0,), 3: (1,)}
    d = 2**(e-2)
    return [2, d], {((-1)**i * pow(5, k, m)) % m: (i, k)
                    for i in range(2) for k in range(d)}


def check(q):
    factors = [(int(p), int(e)) for p, e in sp.factorint(q).items()]
    units = [a for a in range(1, q+1) if gcd(a, q) == 1]
    orders, local = [], []
    for p, e in factors:
        ds, table = unit_coordinates(p, e)
        local.append((p**e, table))
        orders.extend(ds)
    exponent = lcm(*orders) if orders else 1
    chars = list(product(*(range(d) for d in orders)))
    coords = {a: sum((local_table[a % m] for m, local_table in local), ()) for a in units}
    assert len(chars) == len(units) == int(sp.totient(q))
    phases = [[sum(k*v*(exponent//d) for k,v,d in zip(c,coords[a],orders)) % exponent
               for a in units] for c in chars]
    cyclo = sp.Poly(sp.cyclotomic_poly(exponent, X), X, domain=sp.QQ)
    # Independent calculation of the p-adic conductor exponent via the
    # definition: the first reduction through which the character factors.
    result = {}
    for p,e in factors:
        masks = [[i for i,a in enumerate(units)
                  if a % (q//p**(e-j)) == 1 % (q//p**(e-j))]
                 for j in range(e+1)]
        conds = [next(j for j,H in enumerate(masks) if all(row[i] == 0 for i in H))
                 for row in phases]
        for i,a in enumerate(units):
            coeff = [0]*exponent
            for k,row in enumerate(phases):
                coeff[-row[i] % exponent] += conds[k]
            actual = sp.Poly.from_list(list(reversed(coeff)), gens=X, domain=sp.QQ).rem(cyclo)
            expected = (Fraction(e) if a == 1 else Fraction(0)) - sum(
                (Fraction(1,len(H)) for H in masks[:-1] if i in H), Fraction(0))
            expected_scaled = sp.Rational(expected.numerator, expected.denominator)*len(units)
            assert actual == sp.Poly(expected_scaled, X, domain=sp.QQ), (q,p,a,actual,expected)
            # Check explicit edge weight, using valuations rather than masks.
            if a != 1:
                support = [r for r,s in factors if a % (r**s) != 1]
                if support == [p]:
                    v, n = 0, a-1
                    while n % p == 0:
                        v += 1
                        n //= p
                    assert expected == -Fraction(p**v,int(sp.totient(p**e)))
                else:
                    assert expected == 0
            result[p,a] = expected
    # Orthogonality of the square-root correction, also exact.
    for i,a in enumerate(units):
        coeff = [0]*exponent
        for row in phases:
            if all(2*k % exponent == 0 for k in row):
                coeff[-row[i] % exponent] += 1
        roots = sum(b*b % q == a % q for b in units)
        actual = sp.Poly.from_list(list(reversed(coeff)), gens=X, domain=sp.QQ).rem(cyclo)
        assert actual == sp.Poly(roots,X,domain=sp.QQ)
    return result, len(units)


def main():
    moduli = [1,2,3,4,5,8,9,12,15,16,20,24,27,32,36,45,60,72,81,105,120,125,144,180,225]
    checks = 0
    for q in moduli:
        coeff, n = check(q)
        checks += len(coeff)+n
        print(f'q={q:3d}, phi={n:3d}: {len(coeff)} conductor coefficients and {n} square corrections verified')
        if q==15:
            for a in sorted({a for p,a in coeff}):
                if a != 1:
                    print('   ',a,', '.join(f'({coeff[p,a]}) log {p}' for p in (3,5)))
    print(f'PASS: {checks} exact identities over {len(moduli)} moduli.')

if __name__ == '__main__':
    main()

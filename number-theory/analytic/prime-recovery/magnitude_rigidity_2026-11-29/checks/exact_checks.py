#!/usr/bin/env python3
"""Finite exact checks accompanying the mathematical proofs.

This does not certify the asymptotic theorems. It checks local constants,
resonant periodicity, geometric identities, character orthogonality, and
the algebraic-relation rule in explicit nontrivial examples.
Run from any directory: python3 checks/exact_checks.py
Requires SymPy; all assertions use exact arithmetic.
"""
from __future__ import annotations
from fractions import Fraction
from pathlib import Path
from math import gcd, lcm
import json
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]

def periodicity_checks():
    count = 0
    # All cases have a rational coefficient of positive degree, and many
    # have nonintegral higher coefficients; negative coefficients included.
    for denominator in range(2, 13):
        for degree in range(1, 6):
            for shift in range(-3, 4):
                coeffs = [Fraction((-1)**j * (j + shift), denominator + j)
                          for j in range(1, degree + 1)]
                if all(c == 0 for c in coeffs):
                    continue
                period = lcm(*(c.denominator for c in coeffs))
                for n in (-3, 0, 1, 2, 7, 17):
                    difference = sum(c * ((n + period)**j - n**j)
                                     for j, c in enumerate(coeffs, 1))
                    assert difference.denominator == 1
                    count += 1
    return count

def symbolic_checks():
    alpha, beta, w, r, z = sp.symbols('alpha beta w r z')
    geometric = 1 + alpha*w/(1-alpha*w) + beta/w/(1-beta/w)
    target = (1-alpha*beta)/((1-alpha*w)*(1-beta/w))
    assert sp.cancel(geometric-target) == 0
    poisson = 1 + r*z/(1-r*z) + r/z/(1-r/z)
    assert sp.cancel(poisson-(1-r*r)/(1-r*(z+1/z)+r*r)) == 0
    return 2

def exact_constants():
    # With D*r/|b| <= 1/16 and r<=1/4, both derivative majorants
    # increase with r, so evaluating their endpoint proves the bounds.
    r = sp.symbols('r', nonnegative=True)
    h1 = 1/(16*(1-r))
    h2 = (2-r)/(16*(1-r)**2)
    assert sp.simplify(sp.diff(h1,r)-1/(16*(1-r)**2)) == 0
    assert sp.simplify(sp.diff(h2,r)-(3-r)/(16*(1-r)**3)) == 0
    a = sp.simplify(h1.subs(r,sp.Rational(1,4)))
    b = sp.simplify(h2.subs(r,sp.Rational(1,4)))
    assert a == sp.Rational(1,12)
    assert b == sp.Rational(7,36) < sp.Rational(1,4)
    assert 3 * 16**2 == 768
    # Exact rational quadratic-resonance example.
    radius = Fraction(1,4)
    p0 = (1+radius)/(1-radius)
    pthird = (1-radius**2)/(1+radius+radius**2)
    correction = p0/3 + 2*pthird/3
    assert correction == Fraction(65,63)
    assert correction/Fraction(90,1) == Fraction(13,1134)
    # A fixed degree-N schedule really can be constant at N sample points.
    x = sp.symbols('x')
    for N in range(1,9):
        p = sp.prod(x-j for j in range(1,N+1))
        assert sp.degree(p,x)==N
        assert all(p.subs(x,j)==0 for j in range(1,N+1))
    return {'first_derivative_ratio':str(a), 'second_derivative_ratio':str(b),
            'density_constant_numerator':768, 'quadratic_moment_ratio':str(correction),
            'quadratic_moment_pi4_coefficient':'13/1134'}

def character_checks():
    def principal(n): return sp.Integer(1)
    def chi3(n): return sp.Integer({0:0,1:1,2:-1}[n%3])
    def chi4(n): return sp.Integer({0:0,1:1,2:0,3:-1}[n%4])
    def chi5(n): return sp.Integer({0:0,1:1,2:-1,3:-1,4:1}[n%5])
    def quartic5(n): return {0:0,1:1,2:sp.I,3:-sp.I,4:-1}[n%5]
    chars = [principal,chi3,chi4,chi5,quartic5]
    units = [n for n in range(60) if gcd(n,60)==1]
    table = sp.Matrix([[f(n) for f in chars] for n in units])
    gram = (table.conjugate().T*table)/len(units)
    assert gram == sp.eye(len(chars))
    # Nontrivial direction varying through real coefficient vectors.
    vectors = [sp.Matrix([1,-1,0,0,0]), sp.Matrix([2,0,-3,1,0]),
               sp.Matrix([0,1,1,-1,2]),sp.Matrix([1,1,1,1,1])]
    for v in vectors:
        amplitudes = table*v
        mean_square = sum(sp.expand_complex(z*sp.conjugate(z))
                          for z in amplitudes)/len(units)
        assert sp.simplify(mean_square-(v.T*v)[0])==0
    return {'modulus':60,'reduced_classes':len(units),'characters':len(chars),
            'gram_entries_checked':len(chars)**2,'direction_checks':len(vectors)}

def algebraic_relation_checks():
    # Three packets F1=L1*L3, F2=L2/L3, F3=L1*L2.
    # The only primitive lattice relation is F1*F2=F3.
    M = sp.Matrix([[1,0,1],[0,1,-1],[1,1,0]])
    assert M.rank()==2
    assert M.T*sp.Matrix([1,1,-1]) == sp.zeros(3,1)
    C = [sp.Rational(2),sp.Rational(3),sp.Rational(5)]
    terms = {(1,1,0):sp.Rational(5),(0,0,1):sp.Rational(-6)}
    grouped = {}
    for alpha,h in terms.items():
        beta = tuple(M.T*sp.Matrix(alpha))
        grouped[beta] = grouped.get(beta,0) + h*sp.prod(c**a for c,a in zip(C,alpha))
    assert grouped and all(v==0 for v in grouped.values())
    # Exact nonlinear pullback, not just a rank test.
    z1,z2,z3 = sp.symbols('z1 z2 z3',nonzero=True)
    Y = [2*z1*z3,3*z2/z3,5*z1*z2]
    assert sp.cancel(5*Y[0]*Y[1]-6*Y[2])==0
    return {'matrix':[[int(x) for x in row] for row in M.tolist()],'rank':2,
            'identity':'5*Y1*Y2-6*Y3=0','grouped_coefficients':[str(x) for x in grouped.values()]}

def main():
    result = {'status':'pass',
              'scope':'Finite exact checks only; full theorems are proved in the paper.',
              'periodicity_assertions':periodicity_checks(),
              'symbolic_geometric_identities':symbolic_checks(),
              'constants':exact_constants(),
              'characters':character_checks(),
              'algebraic_relations':algebraic_relation_checks()}
    (ROOT/'data').mkdir(exist_ok=True)
    target=ROOT/'data/exact_checks.json'
    target.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))

if __name__=='__main__': main()

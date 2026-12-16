#!/usr/bin/env python3
"""Exact rational verification for the paired-excursion enclosure bound.
No floating-point decisions, external libraries, or search certificates.
Run with Python 3. The displayed decimal approximations are for readability.
"""
from fractions import Fraction as F
from itertools import combinations, product
from math import prod

R = F(3281,1000)
BMAX = F(189,40)
ALPHA = F(19,1000)
KA, KC = F(173,100), F(98,25)
A, C = F(37672,10000), F(76988,10000)
H0 = F(741307,100000)
GRID = 10**9
V = [(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)]

def require(ok, label):
    if not ok:
        raise ArithmeticError(label)

def dot(x,y):
    return sum(a*b for a,b in zip(x,y))

def lerp(a,b,t):
    return tuple((1-t)*x+t*y for x,y in zip(a,b))

def vertices(alpha):
    s = 1-3*alpha
    p = 3-8*alpha
    q = -1+4*alpha
    W = [(p,q,q),(q,p,q),(q,q,p),(-1,-1,-1)]
    return [ [tuple(F(x)*y/s for x,y in zip(w,v)) for w in W] for v in V]

def cbrt_floor(x):
    """Largest k/GRID with (k/GRID)^3 <= x, exactly."""
    require(x >= 0, 'negative radicand')
    n = x.numerator*GRID**3
    d = x.denominator
    l,h = 0,1
    while h**3*d <= n: h *= 2
    while l+1 < h:
        m = (l+h)//2
        if m**3*d <= n: l = m
        else: h = m
    require(l**3*d <= n < (l+1)**3*d, 'cube root floor')
    return F(l,GRID)

def phi(l,b):
    H = b+3-ALPHA*(2*b+9-3*l)
    return A*b+C*l-H*(KA*b+KC*l)/4

def main():
    require(0 < ALPHA < F(1,3), 'tilt range')
    require(H0**3 < 432*(1-3*ALPHA), 'star floor')
    require(KA>0 and KC>0, 'positive shift coefficients')
    require(A>0 and C>0, 'positive minorant coefficients')
    require((1+(BMAX-3)/12)**2 >= (R/3)**3, 'paired-excursion cap')
    W = vertices(ALPHA)
    u0,u1 = tuple(-x for x in V[0]),tuple(-x for x in V[1])
    # Include all exact pairwise vertex-value crossings, not a sample grid.
    ts={F(0),F(1,2)}
    for wi in W:
        for p,q in combinations(wi,2):
            d0=dot(p,u0)-dot(q,u0)
            d1=dot(p,u1)-dot(q,u1)
            if d0 != d1:
                t = d0/(d0-d1)
                if 0<t<F(1,2): ts.add(t)
    ts=sorted(ts)
    print('Exact breakpoint checks (decimal columns are display only)')
    print('t | min shift | certified G - minorant')
    for t in ts:
        u=lerp(u0,u1,t)
        a=max(-dot(v,u) for v in V)
        c=max(dot(v,u) for v in V)
        require(c==1 and a==3-4*t,'P support identities')
        D=KA*a+KC*c
        roots=[]; shifts=[]
        for wi in W:
            mu=sorted(dot(w,u) for w in wi)
            shift=D+mu[0]
            require(shift>0,'nonpositive shift')
            shifts.append(shift)
            roots.append(cbrt_floor(prod(D+x for x in mu[1:])))
        g=H0*sum(roots)/16
        margin=g-A*a-C*c
        require(margin>0,'minorant fails')
        print(f'{t} | {float(min(shifts)):.9f} | {float(margin):.9f}')
    # For fixed b (respectively l), phi is concave in l (respectively b).
    require(3*ALPHA*KC>0 and (1-2*ALPHA)*KA>0,'separate concavity')
    print('\nFour rectangle corners: l, b, phi(l,b)-R')
    for l,b in product((F(3),R),(F(3),BMAX)):
        margin=phi(l,b)-R
        require(margin>0,'rectangle corner fails')
        print(f'{l}, {b}: {margin} = {float(margin):.9f}')
    ub=27/R
    old=F(144,17)
    require(ub<old,'new bound not better')
    print('\nResult: 9/2 <= v_* <=',ub,'=',float(ub))
    print('Upper endpoint reduction:',float(old-ub))
    print('Relative interval-width reduction:',float((old-ub)/(old-F(9,2))))
    print('ALL EXACT CHECKS PASSED')
if __name__=='__main__': main()

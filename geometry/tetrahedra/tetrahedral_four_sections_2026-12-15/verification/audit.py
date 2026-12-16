"""Verify the proposed subdivisions and weights in rational arithmetic.
The input only specifies split indices and choices of weights.
No numbers computed by the interval test of sections.cpp are trusted.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product, combinations
from math import isqrt
import sys
if not __debug__:
    raise RuntimeError("Do not disable assertions")
P = 10**14
R = F(5401, 1000)
indices = range(4)
pairs = tuple(combinations(indices, 2))

def sqrtlo(x):
    return F(isqrt(x.numerator * P**2 // x.denominator), P)

@lru_cache(None)
def power23(l):
    a,b = 0,P+1
    while b-a>1:
        m = (a+b)//2
        if F(m,P)**3 <= l*l:
            a = m
        else:
            b = m
    return F(a,P)

@lru_cache(None)
def edge(s,t,l,m):
    # For fixed first deficit z, the other deficit is limited by
    # z and by (1-t)*z/(s+z). On the second interval y=s+z
    # ranges from max(s,1-t) to 1. Minimize A*y+B/y there.
    if l+m<=1: return F(0)
    def ordered(s,t,l,m):
        d = max(s,1-t)
        if d==0: return F(0)
        A = 1-l
        B = s*m*(1-t)
        if B<=A*d*d:
            minimum = A*d+B/d
        elif B>=A:
            minimum = A+B
        else:
            minimum = 2*sqrtlo(A*B)
        return A*s + m*(1-t) - minimum
    return max(F(0),ordered(s,t,l,m),ordered(t,s,m,l))

def verify(rect, weights, ends):
    global n
    n += 1
    L = sum(map(power23, weights))
    center = sum((a+b)/2 for a,b in rect)
    tangents = []
    for nu in ends:
        denom = 3+3*nu-center
        val = 2*sqrtlo((nu*L)**3 / denom)
        adjust = min(F(21,5)*(1-nu), F(21,50)+F(3,4)*(F(9,10)-nu))
        if ends[0]<F(74,100): adjust+=F(1,1000)
        tangents.append((3+val-R*nu**2-adjust, val/(2*denom)))
    for s in product(*rect):
        h = sum(s)-center
        cost = 2*sum(x*y for x,y in zip(s, weights))
        cost += sum(edge(s[i],s[j],weights[i],weights[j]) for i,j in pairs)
        assert all(a+b*h >= cost for a,b in tangents), (rect,weights,ends,s)

def walk(rect,ends):
    entry=next(lines).split()
    lo,hi=zip(*rect)
    rect=[(max(lo[:i+1]),min(hi[i:])) for i in indices]
    if any(a>b for a,b in rect):
        assert entry == ['empty']
        return
    if entry[0]=='split':
        j=int(entry[1])
        assert j in indices
        a,b = rect[j]
        assert a<b
        mid=(a+b)/2
        for span in [(a,mid),(mid,b)]:
            child=rect.copy()
            child[j]=span
            walk(child,ends)
    else:
        weights=tuple(F(int(x),10000) for x in entry)
        assert len(weights)==4 and all(0<x<=1 for x in weights)
        verify(rect,weights,ends)

if __name__=='__main__':
    n=0
    with open(sys.argv[1],encoding="ascii") as inp:
        lines=iter(inp)
        for j in range(100,66,-2):
            walk([(F(0),F(1))]*4,(F(j-2,100),F(j,100)))
        assert not list(lines)
    print("Rational replay PASS.",n,"boxes.")
    r=lambda x:(1-x)**2*(F(4,3)-x)-1
    assert r(F(996700,10**7))>0>r(F(996701,10**7))
    assert F(90,17)-27/F(103,20)==F(90,1751)
    assert F(1800,341)-27/F(103,20)==F(1260,35123)
    assert (F(3*2**32,22119081575))**3>F(9,50)
    assert (F(3*2**34,88476326298))**3>F(9,50)
    for q_h, a_h, b_h in [
        (F(21,20), F(52880,26481), F(9760000,33392541)),
        (F(10,9), F(2691,1355), F(91854,367205)),
        (F(7,6), F(1752,889), F(24624,112903)),
        (F(5,4), F(592,305), F(3328,18605)),
        (F(4,3), F(141,74), F(405,2738)),
        (F(3,2), F(104,57), F(112,1083)),
    ]:
        z0_h = q_h**3 - 1
        assert 3 + a_h*z0_h - b_h*z0_h**2 == 3*q_h**2
        assert a_h - 2*b_h*z0_h == F(2,1)/q_h
    # The large-scale inequality, checked at the left endpoint.
    A=F(387,100)
    m=(A+3)/4
    assert 216*m*m*(A-m)-(F(540001,100000)+3*A-2*m*m)**3 > F(5,1000)
    assert 3*(A-1)/(A+3)>F(107,100)**3
    assert (A-3)/3>F(65,100)**3
    t=F(65,100)
    assert -t**4-2*t**3+15*t**2+4*t-7>0
    # Both systems of coordinates and their quantitative stability.
    assert F(242,100)*F(30001,30000)+2*F(216,100)-3 < F(3741,1000) < 2*F(188,100)
    eps=F(8,10**7)
    assert 1-eps>F(30000,30001)
    assert 54*eps/(1-eps)<F(7,1000)**2
    assert 6*F(1007,1000)**2/(1-eps)<F(61,10)
    rootup=lambda q:sqrtlo(q)+F(1,P)
    d=rootup(F(61,10)*eps)
    assert 6*eps+rootup(F(3,2))*d < F(4,1000)
    assert 18*eps+F(2008,1000)*(9*eps+3*d)<F(1334,100000)
    assert (d*d/3+rootup(F(8,3))*d)/(1-d)<F(362,100000)<F(1,270)
    print("Scalar checks PASS.")

#!/usr/bin/env python3
"""Certify the rank transitions with rational arithmetic only."""
from fractions import Fraction as F
from math import isqrt

def atan1(q,n=16):
    s=sum(F((-1)**i,(2*i+1)*q**(2*i+1)) for i in range(n))
    return s,s+F(1,(2*n+1)*q**(2*n+1))
a,b=atan1(5); c,d=atan1(239)
PL,PU=F('3.14159265358979323846'),F('3.14159265358979323847')
assert PL<16*a-4*d<16*b-4*c<PU
TL,TU=PL/2,PU/2

def sqrt_bounds(x):
    t=10**13
    i=isqrt(x.numerator*t*t//x.denominator)
    return F(i,t),F(i+1,t)

def arcsin_bound(x):
    # Positive Taylor series, successive term ratio at most x^2.
    assert 0<=x<1
    t=x; s=t
    for j in range(32):
        t *= x*x*F((2*j+1)**2,2*(j+1)*(2*j+3))
        s += t
    return s,s+t*x*x/(1-x*x)

def energy(d,k):
    q=d-k
    if 2*k-d>=0 and (2*k-d)**2>=d:
        return None  # cosine -1 or no feasible interior root
    if k==1:
        lo=hi=F(0)
    elif q==1:
        lo=hi=F(k-1,2)
    else:
        a,b=sqrt_bounds(F(k*(d-1),q))
        lo,hi=(k-b)/(q-1),(k-a)/(q-1)
    return q*(TL+arcsin_bound(lo)[0])**2,q*(TU+arcsin_bound(hi)[1])**2

# Show f increasing up to 5 and decreasing beyond 6, with f(5)>f(6).
aL,aU=PL-TU**2,PU-TL**2
assert 0<aL<aU<1
s5,t5=sqrt_bounds(F(5)); s6,t6=sqrt_bounds(F(6))
assert PL/(2*t5)>aU and PU/(2*s6)<aL
assert PL*s5-5*aU>PU*t6-6*aL

gaps=[]
for d in range(2,50):
    want=1 if d==2 else 2 if d<=5 else 3 if d<=11 else 4 if d<=30 else 5
    win=energy(d,want)
    assert win is not None
    for k in range(1,min(5,d-1)+1):
        candidate=energy(d,k)
        if k!=want and candidate is not None:
            gap=candidate[0]-win[1]
            assert gap>F('.0008'), (d,k,float(gap))
            gaps.append((gap,d,k))

# Beyond rank 50 use monotonicity of the five-zero gain and f(4)
# as the upper bound for the gain of all candidates with k<=4.
g50=50*TL**2-energy(50,5)[1]
f4_upper=2*PU-4*aL
assert g50>f4_upper
gap,d,k=min(gaps)
print('Exact rank comparisons passed for 2 <= d < 50.')
print('Smallest certified gap > 0.0008 (rank %d, rival k=%d).' % (d,k))
print('Rank-50 five-zero gain exceeds the upper bound f(4).')

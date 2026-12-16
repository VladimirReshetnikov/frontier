"""Exact two-harmonic, five-height lower certificate for the square-tail gap."""
from fractions import Fraction as F
from math import comb, factorial
from functools import lru_cache

t = [F(x,100) for x in (255,274,291,308,324)]
h = [x*x for x in t]
k = F(21,20)
a = [F(x,10**6) for x in (642333,288199,45821,14467,11682)]
b_first = [F(-876660,10**6), F(0), F(0), F(0)]
c_first = [F(x,10**6) for x in (237726,-287699,-45320,-13966)]
deg = 95
scale = 10**36

def outward(lo,hi):
    return F((lo*scale).__floor__(),scale),F((hi*scale).__ceil__(),scale)

def tail(x):
    return x**(deg+1)/factorial(deg+1)/(1-x/(deg+2))

@lru_cache(None)
def hyp(x,parity):
    assert 0 <= x < F(221,10)
    s = sum(x**j/factorial(j) for j in range(2-parity,deg+1,2))
    return outward(s,s+tail(x))

def times(u,v):
    e=[x*y for x in u for y in v]
    return min(e),max(e)

def wsum(U,V):
    Z=[times(u,v) for u,v in zip(U,V)]
    return sum(z[0] for z in Z),sum(z[1] for z in Z)

def coeffs(w,first):
    V = [hyp(w*z,0) for z in h]
    fixed = [(x,x) for x in first]
    lo,hi = wsum(fixed,V[:-1])
    return fixed+[times((-hi,-lo),(1/V[-1][1],1/V[-1][0]))]

b = coeffs(k,b_first)
c = coeffs(2*k,c_first)

def qmin(alpha,B,C):
    # Uniform lower bound for alpha+B*p+C*(2*p^2-1), |p|<=1.
    b0=sum(B)/2
    c0=sum(C)/2
    vals = [alpha+c0+b0,alpha+c0-b0]
    if c0>0 and abs(b0)<4*c0:
        vals.append(alpha-c0-b0**2/(8*c0))
    return min(vals)-(B[1]-B[0]+C[1]-C[0])/2

for aj,bj,cj in zip(a,b,c):
    assert qmin(aj,bj,cj)>0

@lru_cache(None)
def pieces(y):
    ds=[max(0,x-y) for x in h]
    A=sum(u*v for u,v in zip(a,ds))
    def fourier(w,cf):
        if not any(ds):return (F(0),F(0))
        ker=[tuple(x/w for x in hyp(w*d,1)) for d in ds]
        return wsum(cf,ker)
    B=fourier(k,b)
    C=fourier(2*k,c)
    return qmin(A,B,C),max(map(abs,B)),max(map(abs,C))

def verify_segment(left,right,depth=0):
    # For fixed p, on a knot interval W''=k² B*p+4k² C*(2p²-1).
    # |B| and |C| are convex by their independent ODEs.
    # Deviation from the chord is at most M*(right-left)²*s*(1-s)/2.
    ml,bl,cl=pieces(left)
    mr,br,cr=pieces(right)
    assert min(ml,mr)>=0
    curvature=k*k*(max(bl,br)+4*max(cl,cr))
    if ml+mr >= curvature*(right-left)**2/2:return
    assert depth<30
    mid=(left+right)/2
    verify_segment(left,mid,depth+1)
    verify_segment(mid,right,depth+1)

for lo,hi in zip([F(0),*h[:-1]],h):verify_segment(lo,hi)

def integral(w,u,t):
    def moment(j):
        return sum(comb(j,i)*u**(j-i)*(-1)**i*(t**(2*i+1)-1)/(2*i+1)
                   for i in range(j+1))
    low=sum(w**(j-1)*moment(j)/factorial(j) for j in range(1,deg+1,2))
    return outward(low,low+(t-1)*tail(w*(u-1))/w)

affine = sum(aj*(u*(v-1)-(v**3-1)/3) for aj,u,v in zip(a,h,t))
wt = affine
for w,cs in [(k,b),(2*k,c)]:
    wt+=wsum(cs,[integral(w,u,v) for u,v in zip(h,t)])[0]
norm=sum(aj*u*u/2 for aj,u in zip(a,h))
print('Floor of 10^9 times the certified lower enclosure:', wt*10**9//norm)
assert wt/norm > F(23345675,10**8)
print('Verified C_2 > 0.23345675.')

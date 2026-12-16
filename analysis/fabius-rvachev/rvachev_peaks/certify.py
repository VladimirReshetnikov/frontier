"""Exact enclosure for the Thue-Morse sup-norm constant. Python >= 3.9.
Every interval endpoint is rational. Do not use -O (assertions required).
"""
from fractions import Fraction as Q
from math import isqrt, factorial

assert __debug__
N=64
S=10**48

def down(x):
    return Q((x*S)//1,S)
def up(x):
    return -down(-x)
def atan_bounds(k):
    t=sum(Q((-1)**i,(2*i+1)*k**(2*i+1)) for i in range(48))
    return t,t+Q(1,97*k**97)
a,b=atan_bounds(5)
c,d=atan_bounds(239)
P=(down(16*a-4*d),up(16*b-4*c))
assert 3<P[0]<P[1]<4
r=isqrt(3*S*S)
L=(Q(r,2*S),Q(r+1,2*S))

def trig(x,odd):
    # Horner evaluation at x of sine or cosine, rounding outwards.
    # Alternating remainder bounded by 2^62 / 62! for x in [0,2].
    assert 0<=x<=2
    lo=hi=Q(0)
    for j in range(30,-1,-1):
        term=Q(1,factorial(2*j+odd))
        lo,hi=down(term-x*x*hi),up(term-x*x*lo)
    err=Q(2**62,factorial(62))
    return down(lo*x**odd-err),up(hi*x**odd+err)

def check(t):
    qlo=qhi=Q(1)
    dlo=dhi=Q(0)
    for j in range(1,N+1):
        t=(1-t)/2
        assert Q(1,4)<=t<Q(1,2)
        lo,hi=(t*z for z in P)
        assert hi<P[0]/2
        sl,sh=trig(lo,1)[0],trig(hi,1)[1]
        cl,ch=trig(hi,0)[0],trig(lo,0)[1]
        assert sl>0 and cl>0
        qlo,qhi=down(qlo*sl/L[1]),up(qhi*sh/L[0])
        l=down(P[0]*cl/sh/2**j)
        u=up(P[1]*ch/sl/2**j)
        if j%2: l,u=-u,-l
        dlo,dhi=dlo+l,dhi+u
    return dlo-Q(4,2**N),dhi+Q(4,2**N),qlo,qhi

left=Q('0.18596963449102024')
right=Q('0.18596963449102025')
lo,_,u,v=check(left)
_,hi,_,_=check(right)
assert lo>0>hi
# |log B(t*)-log B_N(left)| <= 4*(2^-N + width).
e=4*(Q(1,2**N)+right-left)
assert Q('1.04466688187627') < u*(1-e)
assert v/(1-e) < Q('1.04466688187628')
print("Certified with N=64, Machin identity and outward rational arithmetic.")
print("0.18596963449102024 < t* < 0.18596963449102025")
print("1.04466688187627 < C* < 1.04466688187628")

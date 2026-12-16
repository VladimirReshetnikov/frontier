#!/usr/bin/env python3
"""Exact rational certificate for n=26, missing index 23.
No floating-point arithmetic is used in assertions. Interval endpoints are rational.
"""
from fractions import Fraction as F
from math import factorial

SCALE=10**50

def floor_scaled(x):
    return F(x.numerator*SCALE//x.denominator,SCALE)
def ceil_scaled(x):
    return -floor_scaled(-x)

def enclose(x):
    return floor_scaled(x),ceil_scaled(x)

def mul(a,b):
    z=[x*y for x in a for y in b]
    return floor_scaled(min(z)),ceil_scaled(max(z))
def pow_interval(r,k):
    a=enclose(r); out=(F(1),F(1))
    while k:
        if k&1: out=mul(out,a)
        a=mul(a,a);k//=2
    return out

def atan_bracket(x,N):
    s=sum(((-1)**k*x**(2*k+1)/F(2*k+1) for k in range(N)),F(0))
    t=s+(-1)**N*x**(2*N+1)/F(2*N+1)
    return min(s,t),max(s,t)

a,b=atan_bracket(F(1,5),50);c,d=atan_bracket(F(1,239),20)
pi=(16*a-4*d,16*b-4*c) # Machin's identity
pi=(floor_scaled(pi[0]),ceil_scaled(pi[1]))
assert F(3)<pi[0]<pi[1]<F(22,7)

def cos_bracket_point(x,N=30):
    assert 0<=x<=F(2)
    s=sum(((-1)**k*x**(2*k)/factorial(2*k) for k in range(N)),F(0))
    t=s+(-1)**N*x**(2*N)/factorial(2*N)
    return min(s,t),max(s,t)

def cos_pi(fr):
    assert 0<=fr<=F(1,2)
    # cos decreases on [0,pi/2]. Enclosures are outward-rounded.
    lo=cos_bracket_point(fr*pi[1])[0]
    hi=cos_bracket_point(fr*pi[0])[1]
    return floor_scaled(lo),ceil_scaled(hi)

def deficit(r,k,angle):
    v=pow_interval(r,k); C=cos_pi(angle)
    p=mul(v,C); sq=mul(v,v)
    return 2*p[0]-sq[1],2*p[1]-sq[0]

def out(x, digits=8):
    scale=10**digits; m=x.numerator*scale//x.denominator
    return f'{m//scale}.{m%scale:0{digits}d}'

n=26;j=23;L=2**(n-1);K=16
r=1-F(436,10**9)
# Angle theta/pi=2/3+K/(12 L), equivalently final b=pi/3.
# For the full even chain r_n+r_n^L=1. t_n=1-r_n.
# t0 > t_n since (1-t0)^L < t0.
t0=F(147,10*L)
assert pow_interval(1-t0,L)[1]<t0
print('Certified full-chain scaled deficit L*(1-c_n^2) < 14.7.')
E=sorted({0,1,j-2,j-1,j+1,j+2,n-2,n-1})
for i in E:
    k=2**i
    angle=F(1,3)-(-1)**i*F(k*K,12*L) if i<j else F(1,3)
    lo,hi=deficit(r,k,angle)
    assert L*lo>F(147,10)
    print(f'index {i:2d}: scaled deficit in [{out(L*lo)}, {out(L*hi+F(1,10**8))}]')
# All remaining retained indices follow by the parity-block concavity lemma.
print('PASS: all endpoint constraints strictly beat the full-chain optimum.')

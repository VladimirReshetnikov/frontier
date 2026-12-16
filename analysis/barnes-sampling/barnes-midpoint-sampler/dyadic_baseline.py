#!/usr/bin/env python3
"""All comparisons use exact rational arithmetic."""
from fractions import Fraction as F
from math import comb

def row(n,x): return 2*F(n+1)/(n+x)**3
def tail(u,x): return 2/u-(x-1)/u**2-F(1,6)/u**3+(x-1)/(4*u**4)
def sums(B,K):
    s=[B]
    for k in range(1,K+1):
        q,r=divmod(B**(k+1)-sum(comb(k+1,j)*s[j] for j in range(k)),k+1)
        assert r==0
        s.append(q)
    return s
def panel(L,B,x,K):
    h=F(B-1,2); u=L+h+x
    power=sums(B,K)
    # Integer moments of 2*i-(B-1); divide by 2^k afterwards.
    C=[F(sum(comb(k,j)*2**j*(-B+1)**(k-j)*power[j]
             for j in range(k+1)),2**k) for k in range(K+1)]
    return sum(2*(-1)**k*comb(k+2,2)*((L+h+1)*C[k]+C[k+1])/u**(k+3)
               for k in range(K))
def sample(x,J=26,K=95):
    N=2**J-2
    return sum(panel(2**j-1,2**j,x,K) for j in range(J))+tail(N+x+F(1,2),x)


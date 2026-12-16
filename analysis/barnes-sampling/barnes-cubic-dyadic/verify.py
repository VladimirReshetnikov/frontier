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

assert 19*comb(97,2)*2**133 <= 3**95
assert F(3,5)*F(8,7)**5 < 2
nchecks=0
for u in range(1,29):
  for v in range(1,u+1):
    x=F(u,v)
    for N,L in ((0,1),(1,5),(9,32),(15,13)):
        a=N+x+F(1,2); b=a+L
        exact=sum(row(n,x) for n in range(N+1,N+L+1))
        assert abs(exact-tail(a,x)+tail(b,x))<=F(3,5)*(a**-5-b**-5)
        nchecks+=1
mchecks=0
for j in range(8):
  B=2**j; L=B-1; h=F(B-1,2)
  for x in (F(1),F(5,4),F(11,5),F(20),F(99,17)):
    exact=sum(row(n,x) for n in range(L,L+B))
    for K in (3,6,11,17):
        y=panel(L,B,x,K); u=L+h+x
        weights=2*sum(range(L+1,L+B+1))/u**3
        assert abs(y-exact)<=2*weights*comb(K+2,2)/3**K
        assert y==sum(2*F(n+1)/u**3*sum((-1)**k*comb(k+2,2)*((n-L-h)/u)**k
                         for k in range(K)) for n in range(L,L+B))
        mchecks+=1
for x in (F(1),F(5,4),F(11,5),F(20),F(99,17)):
    fast=sample(x)
    # A tighter independent certificate with more panels/terms; no direct
    # enumeration of the large prefix is used for these end-to-end cases.
    better=sample(x,28,102)
    assert abs(fast-better)<F(1,2**129)
    print('x =',x,' dyadic 130-bit rounded numerator:',round(fast*2**130))
print(nchecks,'tail blocks;',mchecks,'direct panel tests; 5 large-prefix cross-checks.')

# Independent absolute test at x=1: the value is pi^2/3.
def atan_bounds(d,m=100):
    s=sum(F((-1)**j,(2*j+1)*d**(2*j+1)) for j in range(m))
    t=s+F((-1)**m,(2*m+1)*d**(2*m+1))
    return min(s,t),max(s,t)
al,ah=atan_bounds(5); bl,bh=atan_bounds(239)
pl,ph=16*al-4*bh,16*ah-4*bl
v=F(round(sample(F(1))*2**130),2**130)
assert pl>0 and pl*pl/3-F(1,2**128)<v<ph*ph/3+F(1,2**128)
assert max(abs(v-pl*pl/3),abs(v-ph*ph/3))<F(1,2**128)
print("Independent Machin interval certifies 128 absolute bits at x=1.")

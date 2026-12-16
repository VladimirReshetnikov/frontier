#!/usr/bin/env python3
"""Numerical illustrations, not a proof or certified interval arithmetic.
Uses prime-power data only for actual q=1,4 tests; no zero list.
Requires numpy and mpmath. Run: python check.py
"""
import math
from functools import lru_cache
import numpy as np
import mpmath as mp

mp.mp.dps = 45
beta = lambda s: mp.dirichlet(s, [0, 1, 0, -1])
ld = mp.diff(beta, 1) / beta(1)
Bz = float(2 + mp.euler - mp.log(4 * mp.pi))
B4chi = float(mp.log(4/mp.pi) - mp.euler + 2*ld)
cz = float(-1-mp.euler)
c4chi = -float(ld)
B4 = (Bz+B4chi)/2
N = 100_000
# Sieve of Eratosthenes, followed by a prime-power sieve.
primes = np.ones(N+1, dtype=bool)
primes[:2] = False
for p in range(2, math.isqrt(N)+1):
    if primes[p]:
        primes[p*p::p] = False
lam = np.zeros(N+1)
for p0 in np.flatnonzero(primes):
    p = int(p0)
    n = p
    while n <= N:
        lam[n] = math.log(p)
        n *= p
n = np.arange(1,N+1)
weights = {1: np.ones(N), 4: (n%2 == 1), 'chi4': np.where(n%4==1,1,np.where(n%4==3,-1,0))}
prefix = {k:(np.r_[0., np.cumsum(lam[1:]*w/n)],np.r_[0.,np.cumsum(lam[1:]*w)]) for k,w in weights.items()}

def S(k,x):
    j = int(x)
    assert 1 <= j <= N
    A,C = prefix[k]
    return A[j]-C[j]/x

def U(z):
    if z == 1: return 1.
    if z == 0: return 0.
    if abs(z) < 1e-3:
        return sum(z**k/(k*(k+1)) for k in range(1,15))
    return 1+(1/z-1)*math.log1p(-z)

def T(a,x):
    z=1/x
    if a==0: return 1-math.log(2)-(U(z)+U(-z))/2
    return math.log(2)-(U(z)-U(-z))/2

def corr_primitive(c,B,parity,x):
    # m=0 for both primitive characters in this demonstration.
    return (-c-B+T(parity,x))/math.sqrt(x)

def V2(x):
    J=math.floor(math.log2(x))
    return math.log(2)*(2.**(-J)+J/x)

@lru_cache(None)
def K(q,a,t):
    if t<0:
        # Every unit modulo 4 is its own inverse.
        return K(q,a,-t)
    x=math.exp(t)
    z=math.sqrt(x)*(S(1,x)-math.log(x)-cz)-corr_primitive(cz,Bz,0,x)
    if q==1: return z
    # Independent imprimitive principal evaluation, including its missing 2 factor.
    principal4=math.sqrt(x)*(S(4,x)-math.log(x)-(cz-math.log(2)))-corr_primitive(cz,Bz,0,x)-math.sqrt(x)*V2(x)
    assert abs(principal4-z)<2e-8,(x,principal4,z)
    beta4=math.sqrt(x)*(S('chi4',x)-c4chi)-corr_primitive(c4chi,B4chi,1,x)
    return (principal4+(1 if a==1 else -1)*beta4)/2

rng=np.random.default_rng(20261128)
print('B_zeta = %.12f; B_chi4 = %.12f; B_4 = %.12f'%(Bz,B4chi,B4))
for q,B in [(1,Bz),(4,B4)]:
    units=[1] if q==1 else [1,3]
    assert abs(K(q,1,0.)-B)<1e-12
    worst_eig=1.
    worst_bound=0.
    for _ in range(100):
        times=rng.uniform(-4,4,9)
        residues=rng.choice(units,9)
        mat=np.array([[K(q,int((a*b)%q or 1),float(t-s)) for b,t in zip(residues,times)] for a,s in zip(residues,times)])
        # q=1 maps the residue 0 to our representative 1.
        mineig=np.linalg.eigvalsh(mat).min()
        worst_eig=min(worst_eig,mineig)
        assert mineig>=-2e-8
        h,t=map(float,rng.uniform(-5,5,2)); b=int(rng.choice(units))
        d=B-K(q,b,h)
        assert d>=-2e-8
        for r,Br in [(q,B)]+([(1,Bz)] if q==4 else []):
            phi_ratio=2 if q==4 and r==1 else 1
            ar=[1] if r==1 else [1,3]
            for a in ar:
                lhs=abs(K(r,int(a*b%r or 1),t+h)-K(r,a,t))**2
                rhs=2*phi_ratio*Br*d
                worst_bound=max(worst_bound,lhs-rhs)
                assert lhs<=rhs+2e-8
    print(f'q={q}: 100 prime-computed Gram matrices, minimum eigenvalue {worst_eig:.6g}; max excess above rigidity bound {worst_bound:.3g}')

# Synthetic modes: repeated frequencies, opposite frequencies, central zeros,
# and exact rational relations; demonstrates no LI/simplicity assumption.
freq=np.array([0., 2.,-2., 2.,-2.,4.,-4.,6.,-6.])
w=np.array([3.,1.,1.,2.,2.,1.,1.,1.,1.])/10
B=w.sum()
for _ in range(1000):
    t,h=rng.uniform(-10,10,2)
    F=lambda u: np.dot(w,np.exp(1j*freq*u)).real
    D=B-F(h)
    assert abs(F(t+h)-F(t))**2 <= 2*B*D+1e-12
    u,v=F(t)/B,F(h)/B
    assert (F(t+h)/B-u*v)**2 <= (1-u*u)*(1-v*v)+1e-12
print('Synthetic spectra: 1000 two- and three-scale inequalities passed.')

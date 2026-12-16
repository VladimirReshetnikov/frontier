#!/usr/bin/env python3
"""Numerical illustration of the limiting fractional-derivative profile.
Requires numpy; no numerical output is used in the proofs.
"""
import numpy as np
from functools import lru_cache
from fractions import Fraction

@lru_cache(None)
def eta(k):
    k=abs(k)
    if k==0: return Fraction(1)
    if k==1: return Fraction(-1,3)
    if k%2==0: return eta(k//2)
    return -(eta(k//2)+eta(k//2+1))/2

@lru_cache(None)
def eta_n(n,k):
    k=abs(k)
    if k==0: return Fraction(1)
    if n==0: return Fraction(0)
    if k%2==0: return eta_n(n-1,k//2)
    return -(eta_n(n-1,k//2)+eta_n(n-1,k//2+1))/2

@lru_cache(None)
def d(k):
    k=abs(k)
    if k==0: return Fraction(0)
    if k==1: return Fraction(1,3)
    if k%2==0: return -2*d(k//2)
    return d(k//2)+d(k//2+1)

def exact_checks():
    for n in range(11):
        seq=np.array([(-1)**j.bit_count() for j in range(2**n)], dtype=np.int64)
        for k in range(min(2**n+1,100)):
            direct=Fraction(int(np.dot(seq[k:],seq[:len(seq)-k])),len(seq))
            assert eta_n(n,k)==direct
            assert abs(direct-eta(k)) <= Fraction(k,2**n)
            assert direct==eta(k)+Fraction(-1,2)**n*d(k)
    print('Exact autocorrelation recurrences and error bounds: passed')

# R_L(2y) times Phi(y)^2, then periodize with lattice spacing 2^(-L-1).
def profile(N=1024,L=3,R=24,H=34):
    m=2**(L+1)
    x=np.arange(N)/N
    freq=np.rint(np.fft.fftfreq(N)*N).astype(int)
    e=np.array([float(eta(int(k))) for k in freq])
    ds=np.array([float(d(int(k))) for k in freq])
    ts=np.array([0.,.125,.25,.375,.5,.625,.75,.875,1.])
    f=np.zeros((len(ts),N))
    for k in range(-R*m,R*m):
        y=(x+k)/m
        ph=np.ones(N)
        for h in range(H): ph*=np.sinc(np.ldexp(y,-h))
        w=ph**2
        for j in range(1,L+1): w*=2*np.sin(np.pi*np.ldexp(y,j))**2
        for i,t in enumerate(ts): f[i]+=w*(np.pi*np.abs(y))**(2*t)
    integrals=(np.fft.fft(f,axis=1).real @ e)/N/m
    P=integrals/integrals[0]*2**(ts*(1-ts))
    Q=(np.fft.fft(f,axis=1).real @ ds)/N/m*(-2)**L/integrals[0]*2**(ts*(1-ts))
    print(f'N={N}, L={L}, R={R}, H={H}, A0≈{integrals[0]:.15g}')
    for t,p,q in zip(ts,P,Q): print(f'{t:5.3f}  {p:.14f}   {p-1:+.6e}  Q={q:+.9e}')

if __name__=='__main__':
    exact_checks()
    for N,L,R,H in [(512,3,16,32),(1024,3,24,34),(2048,4,32,36)]:
        profile(N,L,R,H)

#!/usr/bin/env python3
"""Integer-ratio profile illustrations; requires numpy, not a proof."""
import numpy as np
from functools import lru_cache
from fractions import Fraction
from check import eta
@lru_cache(None)
def eta_b(b,k):
    if b==2: return eta(k)
    k=abs(k)
    if not k: return Fraction(1)
    q,r=divmod(k,b)
    if r==0: return eta_b(b,q)
    if r==1: return -eta_b(b,q)/2
    if r==b-1: return -eta_b(b,q+1)/2
    return Fraction(0)

def profile(b,N=1024,L=2,R=72,H=32):
    m=b**(L+1); x=np.arange(N)/N
    freq=np.rint(np.fft.fftfreq(N)*N).astype(int)
    e=np.array([float(eta_b(b,int(k))) for k in freq])
    ts=np.array([0.,.125,.25,.375,.5,.625,.75,.875,1.])
    f=np.zeros((len(ts),N))
    for k in range(-R*m,R*m):
        y=(x+k)/m; ph=np.ones(N)
        for h in range(H): ph*=np.sinc(y/b**h)
        w=ph**2
        for j in range(1,L+1): w*=2*np.sin(np.pi*y*b**j)**2
        for i,t in enumerate(ts): f[i]+=w*(np.pi*np.sqrt(2/b)*np.abs(y))**(2*t)
    integrals=(np.fft.fft(f,axis=1).real @ e)/N/m
    P=integrals/integrals[0]*b**(ts*(1-ts))
    print(f'b={b}, N={N}, L={L}, R={R}, H={H}, A_b≈{integrals[0]:.15g}')
    for t,p in zip(ts,P): print(f'{t:5.3f}  {p:.12f}   {p-1:+.6e}')
if __name__=='__main__':
    for b in (3,4):
        profile(b,N=512,L=2,R=48,H=24)
        profile(b,N=1024,L=2,R=96,H=28)

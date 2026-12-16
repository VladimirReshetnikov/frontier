#!/usr/bin/env python3
"""Illustration, not a certified numerical proof. Python 3 + numpy + scipy.
Local prime-only reconstruction using the same kernel for zeta and chi mod 4.
No zeros or L-functions are used in computing the statistics.
"""
import argparse, csv, math
from pathlib import Path
import numpy as np
from scipy.interpolate import BSpline


def sieve(n):
    mask = np.ones(n+1, dtype=bool)
    mask[:2] = False
    for p in range(2, math.isqrt(n)+1):
        if mask[p]:
            mask[p*p::p] = False
    return np.flatnonzero(mask)


def kernel(t, h, m):
    # Degree m-1 uniform B-spline, with integral 2h before normalization.
    spl = BSpline.basis_element(np.linspace(-m*h,m*h,m+1), extrapolate=False)
    return np.nan_to_num(spl(t), nan=0.0)/(2*h)


def statistic(tau, V, h, m, logs, weighted, principal, square_principal):
    z = 0.5 - 1j*tau
    main = np.exp(z*V)*(np.sinh(h*z)/(h*z))**m if principal else 0j
    phase = np.exp(-1j*tau*logs)
    ps = np.sum(weighted*phase)
    square = 0.5*np.exp(-1j*tau*V)*np.sinc(h*tau/np.pi)**m if square_principal else 0j
    return main-ps-square


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--V', type=float, default=10)
    ap.add_argument('--h', type=float, default=0.5)
    ap.add_argument('--m', type=int, default=8)
    ap.add_argument('--T', type=float, default=25)
    ap.add_argument('--out', type=Path, default=Path(__file__).with_name('demo.csv'))
    a=ap.parse_args(); V,h,m,T=a.V,a.h,a.m,a.T
    W=h*m
    if not (h>0 and m>=8 and V-W>=1 and T>=0):
        ap.error('Require h>0, m>=8, V-h*m>=1, T>=0.')
    lo,hi=math.ceil(math.exp(V-W)),math.floor(math.exp(V+W))
    if hi>20_000_000: ap.error('Demo sieve capped at 20 million.')
    p=sieve(hi); p=p[p>=lo]; lp=np.log(p.astype(float)); w=lp/np.sqrt(p)*kernel(lp-V,h,m)
    chi4=np.where(p%4==1,1,np.where(p%4==3,-1,0))
    # All computed quantities below depend solely on the primes in [lo, hi].
    ts=np.arange(-math.floor(T*m),math.floor(T*m)+1)/m
    rows=[]
    for t in ts:
        a1=statistic(t,V,h,m,lp,w,True,True)
        a4=statistic(t,V,h,m,lp,w*chi4,False,True)
        rows.append((t,a1.real,a1.imag,abs(a1),a4.real,a4.imag,abs(a4)))
    with a.out.open('w',newline='') as f:
        cw=csv.writer(f);cw.writerow(['tau','zeta_real','zeta_imag','zeta_abs','chi4_real','chi4_imag','chi4_abs']);cw.writerows(rows)
    print(f'V={V:g}, h={h:g}, m={m}, support=[{lo},{hi}], local primes={len(p)}')
    print('Illustration: nonnegative-frequency local maxima with magnitude >= 0.5.')
    arr=np.array(rows)
    for name,j in [('zeta',3),('chi4',6)]:
        idx=np.flatnonzero((arr[1:-1,j]>=arr[:-2,j])&(arr[1:-1,j]>=arr[2:,j])&(arr[1:-1,j]>=.5))+1
        print(name,'central statistic',arr[np.argmin(abs(arr[:,0])),j-2:j+1])
        for i in idx:
            if arr[i,0]>=0: print(f'  tau={arr[i,0]:.5f}, magnitude={arr[i,j]:.8f}, rounded={round(arr[i,j])}')
    print('Floating-point illustration only; no guarantee at this small test scale.')

if __name__=='__main__': main()

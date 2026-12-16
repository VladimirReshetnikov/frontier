#!/usr/bin/env python3
"""Limits of the star tests on uniform 'spiky' data (numerical): sigma_e = s for all pairs, D_ij(u) = max(0, s - (1-s)u/2).
   For these data the area identity gives Phi = 3 + 6 s.  The script finds the least s admitted by all star tests on a grid
   of tilts and shows that the averaged twisted test is violated for every s."""
import numpy as np, itertools
def D(s,u): return max(0.0,s-(1-s)*u/2)
def star_ok(s,grid):
    for p in itertools.combinations_with_replacement(grid,3):
        P=sum(p)
        if P<=1: continue
        lhs=0.0
        for q in p:                       # q<=1: arc at the far end, tilt 1/q-1 ; q>1: arc at the near end, tilt q-1
            lhs+= q*D(s,1/q-1)+(3-q)/4 if q<=1 else D(s,q-1)+(3*q-1)/4
        if lhs+(P-1)*0.75 < 3*(P-1)**(1/3)-1e-12: return False      # h(-v_m)=3/4 for uniform data
    return True
grid=np.concatenate([np.linspace(0.2,1,81),np.linspace(1.05,3,40)])
lo,hi=0.3,0.6
for _ in range(30):
    mid=(lo+hi)/2
    if star_ok(mid,grid): hi=mid
    else: lo=mid
print('least uniform spiky sigma admitted by the star tests: %.4f  ->  3+6 sigma = %.4f,  27/(3+6 sigma) = %.4f'%(hi,3+6*hi,27/(3+6*hi)))
for s in (hi,0.45,0.5,0.6):
    worst=min(12*D(s,u)-12*(np.hypot(1,t)-1)/(np.hypot(1,t)-1+3*t) for t in np.linspace(0.02,1,200) for u in [(np.hypot(1,t)+1+t)/(np.hypot(1,t)-1+3*t)-1])
    print('  sigma=%.4f: least slack of the averaged twisted test: %.4f'%(s,worst))

#!/usr/bin/env python3
"""Exact integer tests of the terminal algebra (not iPRA proof checking)."""
from itertools import product

def upper(r,H,U,T,W,vp,vm,gp,gm,eu):
    return vp+r*T+2*r*gm <= vm+r*H+r*W+r*U+2*r*gp+eu

def lower(r,v,H,U,vp,vm,gp,gm,el,k):
    return v*H+2*r*gp+vm <= vp+k*v*U+2*r*gm+el

for N,b in [(1,5),(3,10),(100,10**9)]:
    E=2*N*N*b
    r,v,U,T=E,E+1,E,10*E+9
    vp,vm=r*U,r*T
    assert E*v <= (E+1)*r and 10*v <= 11*r
    assert upper(r,0,U,T,0,vp,vm,0,0,0)
    assert lower(r,v,0,U,vp,vm,0,0,0,9)
    assert T>10*U
    print(f"counterexample for arbitrary rows: E={E}, T={T}, 10U={10*U}")

# At the extremal short halves, any feasible T-W is bounded above by
# floor((rH+rU+k*vU+e-vH)/r). Thus this checks all W and all choices
# of gain/volume halves for each enumerated rank/height/loss/error tuple.
cases=0
for r,v,H,U in product(range(1,26),range(1,28),range(0,17),range(0,16)):
    if not (r<=v and 10*v<=11*r):
        continue
    for err in range(r*U//10+1):
        maximum=(r*H+r*U+8*v*U+err-v*H)//r
        assert maximum <= 10*U, (r,v,H,U,err,maximum)
        if 9*v*U+r*H+err<=9*r*U+v*H:
            assert (r*H+r*U+9*v*U+err-v*H)//r<=10*U
        cases+=1
print(f"tight and codimension-payment checks: {cases} tuples passed")
# Check the exact arithmetic of the combined level allowance.
cases=0
for E,r,v,ell,U in product(range(10,18),range(1,20),range(1,22),range(0,8),range(0,18)):
    if r<=v and E*v<=(E+1)*r and 2*ell<=U:
        K=(E+1)*(v-r)*ell
        assert K<=v*ell
        assert 2*(3*v*U)+K+v*(ell+U)<=8*v*U
        cases+=1
print(f"two-level payment checks: {cases} tuples passed")

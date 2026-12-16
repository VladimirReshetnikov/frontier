#!/usr/bin/env python3
"""Exact arithmetic companion, NOT a PRA proof checker.
The clock bound is polynomial in H=512**(T+1), rather than exponential in H.
No construction of 2**q or the enormous quadrature is attempted.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from math import factorial, isqrt
import argparse

@dataclass(frozen=True)
class Schedule:
    stages: int
    fixed_budget: int
    radius_offset: int

    def certificate(self, multiplier=1):
        T, c, r = self.stages, max(16,self.fixed_budget), max(1,self.radius_offset)
        assert T >= 0 and multiplier >= 1
        ck = (128*(r+257)**2).bit_length()+2
        H = 512**(T+1)
        C = c+ck+(T+1).bit_length()+32
        A = 16*H*(C+1)
        q = multiplier*A*A  # any q >= A*A is valid
        R = r+256*q
        K = 16*(2*R*R+2*R+q+40)
        ell = (K+1).bit_length()
        b = q.bit_length()
        u = isqrt(q)
        # degree and binary length majorants
        assert K+1 <= 128*(r+257)**2*q*q
        assert ell <= ck+2*b
        assert b <= u
        # worst-case clock with e_exit = B_clock = c
        p_exit = ell+c
        k0=p_exit
        for _ in range(T):
            k0=512*(k0+c+6)+ell
        k0_bound=512**T*(p_exit+2*(c+6)+ell)
        total=k0_bound+c+ell+16
        assert k0 <= k0_bound
        assert total <= H*(C+4*b)
        assert H*(C+4*b) <= u*u <= q
        assert q >= k0+c+ell+16
        # sufficient sample real precision, with real bit-budget c_r=c
        P=max(5*(K+1),5*(k0+c+8))
        d=P//5-1
        assert d>=K and d+1>=2*q and P-(d+1)>=k0+c+3
        return dict(T=T,H=H,C=C,A=A,q=q,R=R,K=K,ell=ell,k0=k0,
                    k0_bound=k0_bound,total_bound=total,P_sample=P)

def check_finite_inequalities():
    for d in range(1,15):
        coeff = [F((j+1)**2,j+2) for j in range(d+1)]
        cap = sum(c*F(1,8)**j for j,c in enumerate(coeff))
        for K in range(d+1):
            tail=sum(c*F(1,16)**j for j,c in enumerate(coeff) if j>K)
            assert tail <= cap*F(1,2)**(K+1)
    for q in range(1,9):
        eps=F(1,2**q)
        for t in range(2**(q-1)+1):
            assert (1-eps)**t >= 1-t*eps >= F(1,2)
    for t in range(1,6):
        for d in range(2*t-1,2*t+8):
            for b in [F(32*t),F(64*t),F(32*t+1)]:
                E=lambda z:sum(z**j/factorial(j) for j in range(d+1))
                assert E(b/16) <= 2*F(1,2**t)*E(b)
    for T in range(12):
        for c in (1,16,64,1000):
            for r in (1,8,100):
                for mul in (1,2,17):
                    Schedule(T,c,r).certificate(mul)
    print('Exact rational and clock regression checks: PASS')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--stages',type=int,default=3)
    p.add_argument('--budget',type=int,default=64)
    p.add_argument('--radius-offset',type=int,default=8)
    p.add_argument('--multiplier',type=int,default=1)
    a=p.parse_args()
    for key,val in Schedule(a.stages,a.budget,a.radius_offset).certificate(a.multiplier).items():
        print(f'{key}: {val}')
    check_finite_inequalities()

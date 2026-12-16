#!/usr/bin/env python3
"""Exact finite illustrations, not a test of the subspace theorem.
All digit extraction uses rational enclosures from Machin's identity.
"""
from fractions import Fraction as F
from itertools import product
from collections import Counter
from math import gcd
import json
from pathlib import Path


def atan_bounds(q, terms):
    a = sum((F((-1)**k, (2*k+1)*q**(2*k+1)) for k in range(terms)), F(0))
    z = a + F((-1)**terms, (2*terms+1)*q**(2*terms+1))
    return min(a,z), max(a,z)


def pi_bounds(terms=200):
    a,A=atan_bounds(5,terms)
    c,C=atan_bounds(239,terms)
    return 16*a-4*C,16*A-4*c


def floor(x):
    return x.numerator//x.denominator


def fixed_floor(lo,hi,scale):
    a,b=floor(lo*scale),floor(hi*scale)
    assert a==b, ('increase precision',scale)
    return a


def word(lo,hi,base,offset,length,h=1):
    return fixed_floor(lo,hi,h*base**(offset+length)) % base**length


def pack(blocks,base,length,Q):
    mod=base**length
    vals=sorted(sum(a*x for a,x in zip(coeff,blocks))%mod for coeff in product(range(Q),repeat=len(blocks)))
    gaps=[b-a for a,b in zip(vals,vals[1:])]+[vals[0]+mod-vals[-1]]
    g=min(gaps)
    return dict(blocks=[str(x) for x in blocks], base=base,length=length,Q=Q,
                coefficient_tuples=len(vals), distinct_residues=len(set(vals)),
                modulus=str(mod), minimum_circular_gap=str(g),
                gap_over_mean=float(F(g*len(vals),mod)))


def R(k):
    return F(4,8*k+1)-F(2,8*k+4)-F(1,8*k+5)-F(1,8*k+6)


def bbp_check(lo,hi):
    # Truncated corrected state represented without taking fractional parts.
    out=[]
    for n in (0,1,5,20,64):
        for T in (0,3,12):
            v=sum((R(k)*F(16)**(n-k) for k in range(n+T+1)),F(0))
            # 0 < R(k) < 4/(8k+1), so tail <= 4*16^(-T)/(15*(8(n+T+1)+1)).
            bound=F(4,15*(8*(n+T+1)+1)*16**T)
            assert v < lo*16**n and hi*16**n < v+bound
            out.append(dict(n=n,T=T,bound=str(bound)))
    return out


def motif_check(lo,hi):
    # Two separate powers, with one lagged extra block of pi; each block is one bit.
    # Use certified 98-bit prefixes at every multiplier; compare target all 8 patterns.
    H=4096; N=96; offsets=(0,7,3); words=Counter(); good=0; errors=[]
    lo2,hi2=lo*lo,hi*hi
    for h in range(1,H+1):
        z=fixed_floor(lo,hi,h*2**N)%2**N
        w=fixed_floor(lo2,hi2,h*2**N)%2**N
        bit=lambda x,j:(x>>(N-1-j))&1
        ct=Counter((bit(z,n),bit(z,n+7),bit(w,n+3)) for n in range(N-7))
        words.update(ct)
        dev=max(abs(F(ct[p],N-7)-F(1,8)) for p in product(range(2),repeat=3))
        errors.append(dev)
        good+=dev<=F(1,10)
    return dict(H=H,N=N,offsets=offsets,observations=H*(N-7),
                counts={''.join(map(str,p)):words[p] for p in sorted(words)},
                expected_frequency=0.125,max_aggregate_deviation=float(max(abs(F(v,H*(N-7))-F(1,8)) for v in words.values())),
                multipliers_all_pattern_errors_at_most_0_1=good,
                median_max_error=float(sorted(errors)[len(errors)//2]))


def finite_arithmetic_checks(lo,hi):
    # Verify the finite tail/carry bound using exact enclosures.
    base=16; m=12; n=(0,17,42); blocks=[word(lo,hi,base,j,m) for j in n]
    mod=base**m; cases=0
    for c in product(range(-3,4),repeat=3):
        if not any(c): continue
        q=sum(v*base**j for v,j in zip(c,n)); assert q!=0
        R0=sum(v*x for v,x in zip(c,blocks))%mod
        rr=min(R0,mod-R0)
        target=F(rr+sum(map(abs,c)),mod)
        L,U=sorted((q*lo,q*hi))
        p=floor((L+U)/2+F(1,2))
        assert max(abs(L-p),abs(U-p)) <= target
        cases+=1
    # Disjoint support ensures nonvanishing when abs(c)<base**m.
    disjoint=0
    for b in (2,3,4):
        for m in (1,2):
            for n in ((0,m,2*m),(1,1+m,3*m+2)):
                for c in product(range(1-b**m,b**m),repeat=3):
                    if any(c): assert sum(v*b**j for v,j in zip(c,n))!=0; disjoint+=1
    return dict(carry_tests=cases,disjoint_support_tests=disjoint)


def main():
    lo,hi=pi_bounds()
    digits=word(lo,hi,16,0,96)
    blocks=[word(lo,hi,16,i,16) for i in (0,32,64)]
    joint=[word(lo,hi,16,0,16),word(lo*lo,hi*hi,16,0,16),word(lo,hi,16,32,16)]
    result=dict(hex_prefix=f'{digits:096x}', packing_pi=pack(blocks,16,16,32),
                packing_joint=pack(joint,16,16,32),motif=motif_check(lo,hi),
                finite_checks=finite_arithmetic_checks(lo,hi),bbp_tail_checks=bbp_check(lo,hi))
    path=Path(__file__).with_name('checks.json')
    path.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))

if __name__=='__main__':main()

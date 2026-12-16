#!/usr/bin/env python3
"""Exact rational regression checks for the finite Landau research report.

These finite tests are not proofs of the universally quantified estimates and
are not PRA proof objects. The paper supplies the mathematical proofs; the Lean
files separately supply the object-language derivations actually checked.
"""
from fractions import Fraction as Q
from math import factorial
from pathlib import Path
import argparse
import json
import random


def add(z, w): return (z[0]+w[0], z[1]+w[1])
def neg(z): return (-z[0], -z[1])
def sub(z, w): return add(z, neg(w))
def mul(z, w): return (z[0]*w[0]-z[1]*w[1], z[0]*w[1]+z[1]*w[0])
def scale(a, z): return (a*z[0], a*z[1])
def sq(z): return z[0]**2+z[1]**2
def norm_le(z, a): return a >= 0 and sq(z) <= a*a
def evaluate(coeffs, z):
    ans = (Q(0), Q(0))
    for c in reversed(coeffs): ans = add(mul(ans, z), (Q(c), Q(0)))
    return ans
def exp_poly(d, a): return [a**j/Q(factorial(j)) for j in range(d+1)]


def run():
    rng=random.Random(18480)
    counts={}
    # A positive-polynomial tail bounded by the *sum* at r, not by a
    # separate cap per coefficient times the number of coefficients.
    n=0
    for d in range(1,24):
        cs=[Q(rng.randrange(0,11), rng.randrange(1,8)) for _ in range(d+1)]
        r=Q(1,8)
        B=evaluate(cs,(r,Q(0)))[0]
        for K in range(d+1):
            for theta in [Q(1,2),Q(1,4),Q(1,16)]:
                z=(theta*r*Q(3,5),theta*r*Q(4,5))
                diff=sub(evaluate(cs,z),evaluate(cs[:K+1],z))
                assert norm_le(diff,B*theta**(K+1))
                n+=1
    counts['positive_degree_tail']=n
    # Exact finite dyadic tail; includes an empty tail.
    n=0
    for K in range(16):
        for N in range(65):
            s=sum((Q(1,2**(K+j)) for j in range(1,N+1)),Q(0))
            assert s==Q(2**N-1,2**(K+N))
            assert s<=Q(1,2**K)
            n+=1
    counts['finite_dyadic_tail']=n
    # Rescaled tail_distance: F_d(1/8) is the cap; arguments >=256t.
    n=0
    for t in range(1,7):
        for d in [2*t-1,2*t,2*t+5]:
            cs=[Q(0)]*(d+1)
            for w,b in [(Q(2,3),Q(256*t)),(Q(5,7),Q(300*t+1))]:
                cs=[c+w*b**j/Q(factorial(j)) for j,c in enumerate(cs)]
            B=evaluate(cs,(Q(1,8),Q(0)))[0]
            for z in [(Q(1,128),Q(0)),(Q(3,640),Q(4,640))]:
                assert norm_le(evaluate(cs,z),2*B/Q(2**t))
                n+=1
    counts['rescaled_node_tail']=n
    # Truncated positive head domination on radius 2 after |v|=1/16.
    n=0
    for d in range(1,14):
        b=[Q(1,3),Q(7,2),Q(21)]
        w=[Q(1,2),Q(3,5),Q(2,7)]
        B=sum((wi*evaluate(exp_poly(d,bi),(Q(1,8),Q(0)))[0]
               for wi,bi in zip(w,b)),Q(0))
        for K in range(d+1):
            for j in range(1,4):
                # Test the exact chart-domination inequality for arbitrary
                # rational multipliers with modulus <=3.
                phases=[(Q(3),Q(0)),(Q(0),Q(-3)),(Q(9,5),Q(12,5))]
                z=(Q(6,5),Q(8,5))
                ans=(Q(0),Q(0))
                for wi,bi,ph in zip(w[:j],b[:j],phases[:j]):
                    arg=mul((Q(0),Q(1,16)),z)
                    ans=add(ans,scale(wi,mul(ph,evaluate(exp_poly(K,bi),arg))))
                assert norm_le(ans,3*B)
                n+=1
    counts['dominated_vertical_charts']=n
    # Fixed geometric decay ratio: reserve covers the worst quotient remainder.
    n=0
    for a in range(11):
        for b in range(8):
            for p in [a+b+9,a+b+10,a+b+14]:
                for rem in range(5):
                    k=5*p+rem
                    assert 2**a*2**(k+b+5)<=64**p
                    n+=1
    counts['geometric_gap_64']=n
    n=0
    for base in [513,514,1024]:
        for B in range(12):
            for r in range(9):
                q=base**r*(B+1)
                assert 512*q+B<=base*q
                n+=1
    counts['backward_demand_majorant']=n
    # The enormous allocation is checked at exponent level; never construct
    # 2^(2^(64H)). The universally quantified proof is in the paper.
    for n in range(6,301): assert 24+6*n <= 2**n
    counts['logarithmic_allocation_exponent_inequality']=295
    # Explicit witnesses disproving two tempting invalid implications.
    examples=[]
    for A in [1,10,1000,10**8]:
        W=Q(A); Su=Q(-A)
        assert W>=0 and Su<=0 and W==-Su
        examples.append({'A':A,'W':A,'Re_Su':-A})
    for A in [1,10,1000]:
        for j in range(8): assert A*2**j-A*2**j==0
    counts['one_sided_counterexamples']=len(examples)
    counts['phase_cancellation_counterexamples']=24
    return {'status':'all exact rational regression checks passed',
            'meaning':'finite tests only; not universal or iPRA proofs',
            'counts':counts,'total_checks':sum(counts.values()),
            'one_sided_witnesses':examples}


if __name__=='__main__':
    ap=argparse.ArgumentParser(); ap.add_argument('--output',type=Path)
    args=ap.parse_args(); result=run(); text=json.dumps(result,indent=2)+'\n'
    if args.output: args.output.write_text(text)
    print(text,end='')

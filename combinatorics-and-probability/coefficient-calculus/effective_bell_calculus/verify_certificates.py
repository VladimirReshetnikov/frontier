#!/usr/bin/env python3
"""Exact checks and rational certificates for Effective Bell Coefficient Calculus.

Python 3 standard library only. Run:
    python3 verify_certificates.py
    python3 verify_certificates.py --benchmark

The benchmark uses only finite rational arithmetic. Logarithms, pi, exponentials,
and factorials are enclosed, not evaluated by a floating-point black box.
The checks supplement the proofs; they are not substitutes for them.
"""
from fractions import Fraction as F
from math import comb, factorial
from functools import lru_cache
from pathlib import Path
import argparse
import json


def falling(n, k):
    if k > n or k < 0:
        return 0
    ans = 1
    for i in range(k):
        ans *= n-i
    return ans


def rising(n, k):
    ans = 1
    for i in range(k):
        ans *= n+i
    return ans


def weight(kind, j):
    """Ordinary coefficient u_j of z^(j+1), with singleton coefficient one."""
    if kind == "sets":
        return F(1, factorial(j+1))
    if kind == "cycles":
        return F(1, j+1)
    if kind == "lists":
        return F(1)
    if kind == "no_triples":
        return F(0) if j == 2 else F(1, factorial(j+1))
    raise ValueError(kind)


def activities(n, r, kind, cutoff=None):
    assert n >= 2*r and r >= 1
    N = n-2*r+1
    a = weight(kind, 1)
    return {j: weight(kind, j)/a**j * F(falling(r, j), rising(N, j-1))
            for j in range(2, min(r, cutoff or r)+1)}


def kernel(n, r, j, k):
    N = n-2*r+1
    disjoint = F(falling(r-j, k), falling(r, k))
    separated = F(rising(N, j-1)*rising(N, k-1), rising(N, j+k-2))
    return 1-disjoint*separated


def bounds(n, r, kind, cutoff=None):
    lam = activities(n, r, kind, cutoff)
    L = sum(lam.values(), F(0))
    delta = sum((x*y*kernel(n, r, j, k)/2
                 for j,x in lam.items() for k,y in lam.items()), F(0))
    U = sum((j*x for j,x in lam.items()), F(0))
    V = sum(((j-1)*x for j,x in lam.items()), F(0))
    eps = U*U/(2*r) + V*V/(2*(n-2*r+2))
    assert 0 <= delta <= eps
    return L, delta, eps


def coefficient_direct(n, r, kind):
    """Compute (n)_r [z^r](f(z)/z)^(n-r) by ordinary polynomial products."""
    base = [F(1)] + [weight(kind, j) for j in range(1,r+1)]
    v = [F(1)] + [F(0)]*r
    for _ in range(n-r):
        v = [sum((v[k]*base[d-k] for k in range(d+1)), F(0))
             for d in range(r+1)]
    return falling(n,r)*v[r]


def profiles(r, start=2):
    """Enumerate exceptional block profiles with total excess at most r."""
    if start > r:
        yield {}
        return
    def rec(j, left, p):
        if j > r:
            yield dict(p)
            return
        for m in range(left//j+1):
            if m:
                p[j] = m
            else:
                p.pop(j, None)
            yield from rec(j+1,left-j*m,p)
        p.pop(j,None)
    yield from rec(start,r,{})


def exact_ratio(n,r,kind):
    N=n-2*r+1
    a=weight(kind,1)
    total=F(0)
    for p in profiles(r):
        d=sum(j*m for j,m in p.items())
        ell=sum((j-1)*m for j,m in p.items())
        term=F(falling(r,d), rising(N,ell))
        for j,m in p.items():
            term *= (weight(kind,j)/a**j)**m/factorial(m)
        total += term
    return total


def interval_add(x,y):
    return x[0]+y[0],x[1]+y[1]


def interval_sub(x,y):
    return x[0]-y[1],x[1]-y[0]


def interval_scale(x,c):
    return (x[0]*c,x[1]*c) if c>=0 else (x[1]*c,x[0]*c)


def round_interval(x,digits=65):
    scale=10**digits
    low=(x[0].numerator*scale)//x[0].denominator
    high=-((-x[1].numerator*scale)//x[1].denominator)
    return F(low,scale),F(high,scale)


def atanh_log_bounds(y,terms=100):
    """For 1 <= y <= 2, bound log y by a positive atanh series."""
    assert 1 <= y <= 2
    t=(y-1)/(y+1)
    term=t
    total=F(0)
    for j in range(terms):
        total += 2*term/(2*j+1)
        term *= t*t
    tail=2*term/((2*terms+1)*(1-t*t))
    return total,total+tail


@lru_cache(None)
def log_two_bounds():
    return round_interval(atanh_log_bounds(F(2)),70)


def log_bounds(x):
    x=F(x)
    assert x>0
    k=x.numerator.bit_length()-x.denominator.bit_length()
    p=F(2**k) if k>=0 else F(1,2**(-k))
    y=x/p
    while y<1:
        y*=2
        k-=1
    while y>=2:
        y/=2
        k+=1
    result=interval_add(atanh_log_bounds(y),interval_scale(log_two_bounds(),k))
    return round_interval(result)


def arctan_bounds(q,terms=120):
    q=F(q)
    total=F(0)
    for k in range(terms):
        total += (-1)**k*q**(2*k+1)/(2*k+1)
    remainder=q**(2*terms+1)/(2*terms+1)
    return (total,total+remainder) if terms%2==0 else (total-remainder,total)


@lru_cache(None)
def log_two_pi_bounds():
    pi=interval_sub(interval_scale(arctan_bounds(F(1,5)),16),
                    interval_scale(arctan_bounds(F(1,239)),4))
    pi=round_interval(pi,65)
    return log_bounds(2*pi[0])[0],log_bounds(2*pi[1])[1]


def log_factorial_bounds(m):
    if m==0:
        return F(0),F(0)
    assert m>0
    main=interval_add(interval_scale(log_bounds(m), F(2*m+1,2)),
                      interval_scale(log_two_pi_bounds(),F(1,2)))
    corr=-m+F(1,12*m)-F(1,360*m**3)
    # Alternating Stirling remainder: 0 < R < 1/(1260 m^5).
    return main[0]+corr,main[1]+corr+F(1,1260*m**5)


def exp_bounds(x,terms=110):
    x=F(x)
    if x<0:
        a,b=exp_bounds(-x,terms)
        return 1/b,1/a
    if x==0:
        return F(1),F(1)
    assert x<10, "For this artifact only bounded mantissas are exponentiated."
    term=F(1)
    total=F(1)
    for k in range(1,terms+1):
        term *= x/k
        total += term
    nxt=term*x/(terms+1)
    upper=total+nxt/(1-x/(terms+2))
    return total,upper


def decimal_floor(x,digits=12):
    scale=10**digits
    v=(x.numerator*scale)//x.denominator
    sign="-" if v<0 else ""
    v=abs(v)
    return f"{sign}{v//scale}.{v%scale:0{digits}d}"


def decimal_ceil(x,digits=12):
    scale=10**digits
    v=-((-x.numerator*scale)//x.denominator)
    sign="-" if v<0 else ""
    v=abs(v)
    return f"{sign}{v//scale}.{v%scale:0{digits}d}"


def benchmark(kind,n=10**12,r=2*10**6,J=4):
    N=n-2*r+1
    L,delta,eps=bounds(n,r,kind,J)
    # Both sets and cycles satisfy b_j <= 2^j.
    q=F(2*r,N)
    assert q<1
    tail=N*q**(J+1)/(1-q)
    a=weight(kind,1)
    logD=interval_sub(log_factorial_bounds(n),log_factorial_bounds(n-2*r))
    logD=interval_sub(logD,log_factorial_bounds(r))
    logD=interval_add(logD,interval_scale(log_bounds(a),r))
    exponent=35664463 if kind=="sets" else 35664464
    logs=interval_sub((logD[0]+L-delta,logD[1]+L+tail),
                      interval_scale(log_bounds(10),exponent))
    logs=round_interval(logs,60)
    result=(exp_bounds(logs[0])[0],exp_bounds(logs[1])[1])
    return {
        "kind":kind,"n":n,"r":r,"cutoff":J,"power_of_10":exponent,
        "mantissa_lower":decimal_floor(result[0]),
        "mantissa_upper":decimal_ceil(result[1]),
        "Lambda_lower":decimal_floor(L,18),
        "Lambda_upper":decimal_ceil(L,18),
        "delta_upper":decimal_ceil(delta,18),
        "simple_epsilon_upper":decimal_ceil(eps,18),
        "tail_upper":decimal_ceil(tail,22),
        "analytic_log_width_upper":decimal_ceil(logs[1]-logs[0],18),
        "arithmetic":"Exact Fraction; outward decimal rounding",
        "log_terms":100,"exponential_terms":110,"arctan_terms":120,
        "log_factorial_remainder":"0 < R < 1/(1260*m**5)"
    }


def verify():
    counts={"core_identities":0,"kernel_symmetries":0,"log_bounds":0}
    for kind in ("sets","cycles","lists","no_triples"):
        for r in range(1,8):
            for n in (2*r,2*r+1,3*r+3):
                direct=coefficient_direct(n,r,kind)
                D=F(falling(n,2*r),factorial(r))*weight(kind,1)**r
                assert direct == D*exact_ratio(n,r,kind)
                counts["core_identities"]+=1
                bounds(n,r,kind)
        for r in range(2,9):
            n=100*r*r
            L,delta,eps=bounds(n,r,kind)
            exact=exact_ratio(n,r,kind)
            upper_lower=exp_bounds(L)[0]
            lower_upper=exp_bounds(L-delta)[1]
            assert lower_upper <= exact <= upper_lower
            counts["log_bounds"]+=1
    for r in range(2,11):
        n=3*r
        for j in range(2,r+1):
            for k in range(2,r+1):
                K=kernel(n,r,j,k)
                assert K==kernel(n,r,k,j)
                assert 0<=K<=1
                assert K<=F(j*k,r)+F((j-1)*(k-1),n-2*r+2)
                counts["kernel_symmetries"]+=1
    return counts


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--benchmark",action="store_true")
    parser.add_argument("--output",type=Path)
    args=parser.parse_args()
    result={"status":"passed","exact_checks":verify()}
    if args.benchmark:
        result["benchmarks"]=[benchmark(k) for k in ("sets","cycles")]
    output=json.dumps(result,indent=2)+"\n"
    if args.output:
        args.output.write_text(output)
    print(output,end="")


if __name__=="__main__":
    main()

#!/usr/bin/env python3
"""Exact rational checks and small exhaustive examples for the research note.

No dependencies beyond Python 3. The checks do not verify Lieb's theorem or
replace the mathematical proof. They test the scalar optimization, coordinate
construction, projective-plane examples, and the finite minimax comparisons.
"""
from fractions import Fraction as F
from itertools import combinations, product
from math import ceil, log
import json
import random


def profile(R, L, t):
    R, L = F(R), F(L)
    return R * (1 - (1 - L / R) ** t)


def lower(d, s, u, v, t, rho=F(0)):
    L = (1-u-rho)*s
    H = (1+v)*F(s*s,d)
    assert 0 < L <= d
    R = max(L, L*L/H)
    return ceil(profile(R,L,t)), R, L


def shift(mask, g, r):
    return ((mask << g) | (mask >> (r-g))) & ((1 << r)-1)


def max_union(mask, r, t):
    # Translate all shifts by the negative of one of them, so 0 is included.
    t = min(t, r)
    shifts = [shift(mask,g,r) for g in range(r)]
    out = 0
    for tail in combinations(range(1,r),t-1):
        m = mask
        for g in tail:
            m |= shifts[g]
        out = max(out, m.bit_count())
    return out


def cyclic_minimax(r,k,t):
    # By translation invariance we may require the original set to contain 0.
    best = r+1
    witness = None
    for tail in combinations(range(1,r),k-1):
        mask = 1 + sum(1 << j for j in tail)
        score = max_union(mask,r,t)
        if score < best:
            best,witness = score,[0,*tail]
    return best,witness


def prime_projective_plane(q):
    # q prime only in this numerical test. Canonical representatives modulo q.
    def canonical(x):
        c = next(a for a in x if a)
        inv = pow(c,-1,q)
        return tuple((a*inv)%q for a in x)
    pts = sorted({canonical(x) for x in product(range(q), repeat=3) if any(x)})
    lines = [frozenset(i for i,x in enumerate(pts)
                       if sum(a*b for a,b in zip(x,n))%q==0) for n in pts]
    d,s=q*q+q+1,q+1
    assert len(pts)==len(lines)==d
    assert all(len(line)==s for line in lines)
    assert all(sum(i in line for line in lines)==s for i in range(d))
    assert all(len(x&y)==1 for x,y in combinations(lines,2))
    rank=max(len(x|y) for x,y in combinations(lines,2))
    assert rank==2*q+1==ceil(profile(d,s,2))
    return dict(q=q,d=d,s=s,max_rank=rank,universal_bound=ceil(profile(d,s,2)))


def run():
    rng=random.Random(20261128)
    scalar=0
    for _ in range(4000):
        d=rng.randint(1,20)
        eig=[F(rng.randint(0,20),20) for _ in range(d)]
        ell=sum(eig); m=sum(x*x for x in eig)
        if ell==0: continue
        L=ell*F(rng.randint(1,20),20)
        H=m+F(rng.randint(0,20),20)
        R=max(L,L*L/H)
        for t in range(1,9):
            assert sum(1-(1-x)**t for x in eig) >= profile(R,L,t)
            scalar+=1
    # Exact scalar comparison with the rounded construction's covariance.
    rounding=0
    for d in range(1,30):
        for s in range(1,35):
            for u,v in [(F(0),F(0)),(F(1,10),F(1,5)),(F(1,2),F(1,3))]:
                L=(1-u)*s
                if L>d: continue
                R=max(L,(1-u)**2*d/(1+v)); r,k=ceil(R),ceil(L)
                assert 1<=k<=min(s,r)<=d
                assert F(d)*L*L/r<=(1+v)*s*s
                for t in range(1,6):
                    assert 0<=profile(r,k,t)-profile(R,L,t)<=1+t
                    rounding+=1
    cyclic=[]
    for r in range(2,10):
        for k in range(1,r+1):
            for t in range(1,min(4,r)+1):
                actual,witness=cyclic_minimax(r,k,t)
                bound=ceil(profile(r,k,t))
                assert bound<=actual<=r
                assert max_union(sum(1<<j for j in witness),r,t)==actual
                cyclic.append(dict(r=r,k=k,t=t,guarantee=bound,cyclic_minimax=actual,witness=witness))
    # A genuine finite gap is allowed by the asymptotic theorem.
    examples=[x for x in cyclic if x['cyclic_minimax']>x['guarantee']]
    source=[]
    for K in [1,2,10,100,10000]:
        eta=F(3,80*K)
        for d,s in [(1000,20),(1000,700),(1000,1000),(13,3)]:
            u=v=rho=eta
            assert (1-u)*s<=d
            L=(1-u-rho)*s; H=(1+v)*F(s*s,d)
            R=max(L,L*L/H)
            assert 1-R/d<=F(3,16*K)
            q=L/R
            t=1 if q==1 else ceil(float(1/q)*log(2*K))
            assert profile(R,L,t)>=F(d)*(1-F(1,K))
            assert t*s<=d*(log(K)+2)
            source.append(dict(K=K,d=d,s=s,t=t,rank_lower=ceil(profile(R,L,t))))
    # Example from the article's envelope certificate, no source restriction.
    d,s,u,v=1000,20,F(1,100),F(1,100)
    example=[]
    for t in [1,10,50,96,97,100,148,261]:
        b,R,L=lower(d,s,u,v,t)
        example.append(dict(t=t,rank_guarantee=b))
    assert lower(d,s,u,v,96)[0]<840<=lower(d,s,u,v,97)[0]
    return dict(status='PASS',scalar_inequalities=scalar,rounded_constructions=rounding,
                cyclic_cases=len(cyclic),cyclic_minimax_table=cyclic,
                cyclic_gaps=len(examples),projective_planes=[prime_projective_plane(q) for q in [2,3,5,7]],
                source_budget_cases=source,article_parameter_example=example)

if __name__=='__main__':
    print(json.dumps(run(),indent=2))

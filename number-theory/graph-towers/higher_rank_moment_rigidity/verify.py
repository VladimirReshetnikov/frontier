#!/usr/bin/env python3
"""Exact example checks for moment_rigidity.tex. Python >= 3.8; no dependencies.
These tests check examples, not the general theorems or the GRH input.
"""
from itertools import product
from math import factorial
from random import Random


def compositions(n, d):
    if d == 1:
        yield (n,)
    else:
        for a in range(n + 1):
            for tail in compositions(n-a, d-1):
                yield (a,) + tail


def rank_mod(rows, p):
    a = [list(row) for row in rows]
    r = 0
    for c in range(len(a[0])):
        k = next((k for k in range(r, len(a)) if a[k][c] % p), None)
        if k is None:
            continue
        a[r], a[k] = a[k], a[r]
        f = pow(a[r][c] % p, -1, p)
        a[r] = [x*f % p for x in a[r]]
        for k in range(r+1, len(a)):
            f = a[k][c]
            a[k] = [(x-f*y) % p for x,y in zip(a[k],a[r])]
        r += 1
        if r == len(a):
            break
    return r


def first_polynomial_moment(S, p):
    d, m = len(S[0]), len(S)
    assert rank_mod(S, p) == d and p > 2*m
    for j in range(1, m+1):
        for alpha in compositions(2*j, d):
            # The multinomial factor is a unit since 2*j < p.
            value = 0
            for v in S:
                term = 1
                for x, k in zip(v, alpha):
                    term = term * pow(x, k, p) % p
                value += term
            if value % p:
                return j
    raise AssertionError('Newton bound failed')


def reps(p, d):
    for k in range(d):
        for a in product(range(p), repeat=d-k-1):
            yield (0,)*k+(1,)+a


def depth(S, u, p):
    squares = [pow(sum(a*b for a,b in zip(v,u)), 2, p) for v in S]
    powers = [1] * len(S)
    for k in range(1, len(S)+1):
        powers = [x*y % p for x,y in zip(powers,squares)]
        if sum(powers) % p:
            return k
    raise AssertionError('no nonzero directional moment')


def radial_steps(coeffs, d):
    return [tuple(a if k == j else 0 for k in range(d))
            for j in range(d) for a in coeffs]


def roots_coeffs(p, s):
    squares = {a for a in range(1,p) if pow(a,s,p)==1}
    assert len(squares)==s
    return [next(x for x in range(1,p) if x*x%p==a) for a in sorted(squares)]


def projective_count(S,p):
    d,m = len(S[0]),len(S)
    counts = [0]*(m+1)
    for u in reps(p,d):
        counts[depth(S,u,p)] += 1
    P = (p**d-1)//(p-1)
    assert sum(counts)==P
    return 2*sum(i*c for i,c in enumerate(counts)),counts


def favorable(p,d,s):
    assert p > max(2*d*s,(d*s)**2) and (p-1)%(2*s)==0
    S = radial_steps(roots_coeffs(p,s),d)
    assert first_polynomial_moment(S,p)==s
    A,hist=projective_count(S,p)
    Z=[0]*d
    for u in reps(p,d):
        Z[0]+=1
        y=[pow(x,2*s,p) for x in u]
        for j in range(1,d):
            if sum(pow(x,j,p) for x in y)%p:
                break
            Z[j]+=1
    assert A==2*s*sum(Z)
    if d>=2:
        assert Z[-1]==(factorial(d-1)*(2*s)**(d-1) if (p-1)%(2*s*d)==0 else 0)
    assert all(hist[k]==0 for k in range(1,len(hist)) if k%s)
    print(f'Favorable p={p}, d={d}, m={d*s}: t={s}, Z={Z}, A_max={A}, nu_1={A-d}')
    print('  depth histogram:',{j:n for j,n in enumerate(hist) if n})
    return A


def unfavorable(p,d,s):
    assert s==3 and (p-1)%6!=0
    a,b=next((a,b) for a,b in product(range(1,p),repeat=2)
             if len({1,a*a%p,b*b%p})==3 and (1+a*a+b*b)%p==0)
    S=radial_steps([1,a,b],d)
    t=first_polynomial_moment(S,p)
    assert t==s-1
    A,hist=projective_count(S,p)
    P=(p**d-1)//(p-1)
    assert 2*t*P<=A and (A-2*t*P)*(p-1)<=4*t*(d*s-t)*p**(d-1)
    print(f'Unfavorable p={p}, d={d}, m={d*s}: witness coefficients=[1,{a},{b}], t={t}, A(witness)={A}')
    print('  depth histogram:',{j:n for j,n in enumerate(hist) if n})


def det_bareiss(a):
    a=[list(r) for r in a]
    n=len(a)
    sign,den=1,1
    for k in range(n-1):
        if a[k][k]==0:
            r=next((r for r in range(k+1,n) if a[r][k]),None)
            if r is None:
                return 0
            a[k],a[r]=a[r],a[k]
            sign=-sign
        pivot=a[k][k]
        for i in range(k+1,n):
            for j in range(k+1,n):
                num=a[i][j]*pivot-a[i][k]*a[k][j]
                a[i][j],rem=divmod(num,den)
                assert rem==0
            a[i][k]=0
        den=pivot
    return sign*a[-1][-1] if n else 1


def valuation(a,p):
    assert a>0
    k=0
    while a%p==0:
        a//=p
        k+=1
    return k


def check_graph(p,n,S):
    d=len(S[0]); m=len(S); q=p**n
    A,_=projective_count(S,p)
    expected=A*sum(p**((d-1)*h) for h in range(n))-d*n
    vertices=list(product(range(q),repeat=d)); pos={u:i for i,u in enumerate(vertices)}
    N=len(vertices)
    L=[[0]*N for _ in range(N)]
    for i,u in enumerate(vertices):
        for v in S:
            j=pos[tuple((x+y)%q for x,y in zip(u,v))]
            L[i][i]+=1; L[j][j]+=1; L[i][j]-=1; L[j][i]-=1
    tau=det_bareiss([r[:-1] for r in L[:-1]])
    observed=valuation(tau,p)
    assert observed==expected
    print(f'Matrix-tree check p={p}, n={n}, d={d}, m={m}, vertices={N}: v_p={observed}, A={A}, MATCH')


def random_checks():
    rng=Random(20261129)
    checked=0
    for p,d,m in [(11,2,4),(13,3,6),(17,4,7),(19,3,8)]:
        for _ in range(30):
            S=[tuple(rng.randrange(p) for _ in range(d)) for _ in range(m)]
            if rank_mod(S,p)!=d:
                continue
            t=first_polynomial_moment(S,p)
            assert d*t<=sum(any(v) for v in S)
            checked+=1
    print(f'Seeded random polynomial checks of d*t <= number of nonzero vectors: {checked} cases')


def main():
    favorable(97,3,3)
    favorable(109,3,3)
    favorable(137,2,4)
    unfavorable(101,3,3)
    S=[(1,0),(0,1),(3,4),(-4,3)]
    assert first_polynomial_moment(S,13)==2
    assert len({tuple(x*pow(next(y for y in v if y%13)%13,-1,13)%13 for x in v) for v in S})==4
    print('s=2 exception: t=2 in dimension 2 with four distinct radial lines over F_13')
    check_graph(7,1,[(1,0),(0,1),(1,1)])
    check_graph(7,1,[(1,),(2,),(3,)]) # boundary 2r=p-1
    check_graph(5,2,[(1,),(2,)])
    check_graph(5,1,[(1,0),(0,1)])
    # Same residue list, different integer lifts, same p-adic valuation.
    check_graph(5,2,[(6,),(12,)])
    random_checks()
    print('All exact example checks passed.')


if __name__=='__main__':
    main()

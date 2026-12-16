#!/usr/bin/env python3
"""Exact finite checks for paper.tex, standard-library Python only.

Matrices are tuples of column bitmasks over F_2. All inequalities are
checked after squaring, with Fraction; no floating point is used.
These checks do not prove the general theorems or GRH.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import prod, isqrt
from random import Random


def dot(x, y):
    return (x & y).bit_count() % 2


def apply(a, x):
    ans = 0
    for i, c in enumerate(a):
        if (x >> i) & 1:
            ans ^= c
    return ans


def mul(a, b):
    return tuple(apply(a, c) for c in b)


def transpose(a, rows):
    return tuple(sum(((c >> i) & 1) << j for j, c in enumerate(a))
                 for i in range(rows))


def basis(vectors):
    pivots = {}
    for v in vectors:
        while v:
            i = v.bit_length() - 1
            if i not in pivots:
                pivots[i] = v
                break
            v ^= pivots[i]
    return tuple(pivots.values())


def span(vectors):
    s = {0}
    for v in vectors:
        s |= {x ^ v for x in s}
    return tuple(sorted(s))


def key_basis(w):
    return basis(w)


def ident(n):
    return tuple(1 << i for i in range(n))


@lru_cache(None)
def inv(a):
    n = len(a)
    pre = {apply(a, x): x for x in range(1 << n)}
    return tuple(pre[1 << i] for i in range(n))


@lru_cache(None)
def dual(a):
    return transpose(inv(a), len(a))


@lru_cache(None)
def gl(n):
    return tuple(a for a in product(range(1 << n), repeat=n) if len(basis(a)) == n)


def pack(a, rows):
    return sum(c << (j * rows) for j, c in enumerate(a))


def unpack(a, rows, cols):
    return tuple((a >> (j * rows)) & ((1 << rows) - 1) for j in range(cols))


def nframes(n, r):
    return prod((1 << n) - (1 << i) for i in range(r))


def eta(n, r):
    return F((-1)**r * 2**(r*(r-1)//2), nframes(n, r)) if r else F(1)


def cp(seq):
    ct = Counter(seq)
    den = sum(ct.values())
    return F(sum(x*x for x in ct.values()), den*den)


def block(g, A, B):
    return pack(mul(transpose(A, len(g)), mul(g, B)), len(A))


def walsh(ct, mode):
    return sum((-1 if dot(z, mode) else 1) * v for z, v in ct.items())


def uniform_counts(S):
    return {g: F(1, len(S)) for g in S}


def ratio_law(S, T):
    c = Counter(mul(inv(a), b) for a in S for b in T)
    den = len(S)*len(T)
    return {g: F(v, den) for g, v in c.items()}


def get_output(mu, A, B):
    ct = Counter()
    for g, v in mu.items():
        ct[block(g, A, B)] += v
    return ct


def mode_info(k, m):
    for D in range(1, 1 << (k*m)):
        d = unpack(D, k, m)
        u, v = span(d), span(transpose(d, k))
        r = len(basis(d))
        assert len(u) == len(v) == 1 << r
        yield D, r, u, v


def test_law(mu, A, B, frame_prob_left, frame_prob_right):
    n, k, m = len(next(iter(mu))), len(A), len(B)
    P = get_output(mu, A, B)
    H = get_output(uniform_counts(gl(n)), A, B)
    assert sum(P.values()) == sum(H.values()) == 1
    raw2 = centered2 = F(0)
    lefts, rights = {}, {}
    rank_count = Counter()
    for D, r, U, V in mode_info(k, m):
        rank_count[r] += 1
        if U not in lefts:
            lefts[U] = frame_prob_left(mul(A, key_basis(U)))
        if V not in rights:
            rights[V] = frame_prob_right(mul(B, key_basis(V)))
        s1, s0 = lefts[U], rights[V]
        base = F(1, nframes(n, r))
        assert s1 >= base and s0 >= base
        w = walsh(P, D)
        assert walsh(H, D) == eta(n, r)
        assert w*w <= 2**(n*r)*s1*s0
        assert (w-eta(n,r))**2 <= 2**(n*r)*(s1-base)*(s0-base)
        raw2 += w*w
        centered2 += (w-eta(n,r))**2
    upper = upper_c = F(0)
    for r in range(1, min(k,m)+1):
        assert rank_count[r] == nframes(k,r)*nframes(m,r)//nframes(r,r)
        sl = [x for w,x in lefts.items() if len(w)==1<<r]
        sr = [x for w,x in rights.items() if len(w)==1<<r]
        base = F(1,nframes(n,r))
        upper += 2**(n*r)*nframes(r,r)*sum(sl)*sum(sr)
        upper_c += 2**(n*r)*nframes(r,r)*sum(x-base for x in sl)*sum(x-base for x in sr)
    assert raw2 <= upper and centered2 <= upper_c
    assert centered2 == 2**(k*m)*sum((P[z]-H[z])**2 for z in range(1<<(k*m)))
    assert raw2 == 2**(k*m)*sum((P[z]-F(1,2**(k*m)))**2 for z in range(1<<(k*m)))
    tv = sum(abs(P[z]-H[z]) for z in range(1<<(k*m)))/2
    assert 4*tv*tv <= centered2


def test_sources(S,T,A,B):
    return test_law(ratio_law(S,T), A,B,
                    lambda x: cp(mul(dual(a), x) for a in S),
                    lambda z: cp(mul(b,z) for b in T))


def test_positive_type(mu,A,B):
    # Inputs constructed as mixtures of autocorrelations; positivity follows
    # from the Gram realization, not a floating-point eigenvalue check.
    return test_law(mu,A,B,
                    lambda x: sum(v for g,v in mu.items() if mul(dual(g),x)==x),
                    lambda z: sum(v for g,v in mu.items() if mul(g,z)==z))


def check_haar():
    count=0
    for n in range(1,5):
        for r in range(1,min(n,2)+1):
            frames=[pack(a,n) for a in product(range(1<<n),repeat=r) if len(basis(a))==r]
            assert len(frames)==nframes(n,r)
            for x in frames:
                total=sum(1-2*dot(x,z) for z in frames)
                assert total==(-1)**r * 2**(r*(r-1)//2)
                count += 1
    return count


def null_vector(rows, width):
    """One nonzero vector in a rational nullspace (Gaussian elimination)."""
    a=[list(map(F,row)) for row in rows]
    pivot_cols=[]
    i=0
    for j in range(width):
        k=next((k for k in range(i,len(a)) if a[k][j]),None)
        if k is None:
            continue
        a[i],a[k]=a[k],a[i]
        p=a[i][j]; a[i]=[x/p for x in a[i]]
        for k in range(len(a)):
            if k != i and a[k][j]:
                p=a[k][j]; a[k]=[x-p*y for x,y in zip(a[k],a[i])]
        pivot_cols.append(j); i+=1
        if i==len(a): break
    free=next(j for j in range(width) if j not in pivot_cols)
    ans=[F(0)]*width; ans[free]=F(1)
    for i,j in enumerate(pivot_cols): ans[j]=-a[i][free]
    assert all(sum(x*y for x,y in zip(row,ans))==0 for row in rows)
    return ans


def check_sharp(n,r):
    N=2**(n*r); root=isqrt(N); assert root*root==N
    frames=[x for x in range(N) if len(basis(unpack(x,n,r)))==r]
    others=[x for x in range(N) if x not in set(frames)]
    assert 2*len(frames)>N
    h=null_vector([[1-2*dot(x,z) for z in frames] for x in others],len(frames))
    jh=[sum((1-2*dot(x,z))*v for z,v in zip(frames,h))/root for x in frames]
    assert sum(h)==sum(jh)==0
    norm=sum(v*v for v in h); assert norm==sum(v*v for v in jh)>0
    t=F(1,2*len(frames))/max(max(map(abs,h)),max(map(abs,jh)))
    p=[F(1,len(frames))+t*v for v in h]
    q=[F(1,len(frames))+t*v for v in jh]
    assert min(p+q)>0 and sum(p)==sum(q)==1
    coeff=sum((1-2*dot(x,z))*a*b for x,a in zip(frames,p) for z,b in zip(frames,q))
    e1=sum(a*a for a in p)-F(1,len(frames))
    e0=sum(b*b for b in q)-F(1,len(frames))
    assert e1==e0==t*t*norm
    assert coeff-eta(n,r)==root*e1
    return f'n={n}, r={r}, exact excess={e1}, centered coefficient={coeff-eta(n,r)}'


def check_symplectic():
    n=4; J=(4,8,1,2)
    group=tuple(g for g in gl(n) if mul(transpose(g,n),mul(J,g))==J)
    assert len(group)==720
    for r in [1,2]:
        frames=[a for a in product(range(1<<n),repeat=r) if len(basis(a))==r]
        by_gram=Counter(mul(transpose(a,n),mul(J,a)) for a in frames)
        for gram,count in by_gram.items():
            a=next(a for a in frames if mul(transpose(a,n),mul(J,a))==gram)
            orbit={mul(g,a) for g in group}
            assert len(orbit)==count
            assert 3*count>=2*2**(n*r-r*(r-1)//2)
    # Test a proper subgroup with the ambient Haar baseline and no transitivity assumption.
    rng=Random(414)
    for _ in range(6):
        S=rng.sample(group,17); T=rng.sample(group,23)
        test_sources(S,T,(1,2),(4,8))
    return len(group)


def main():
    print('Haar full-frame Fourier rows checked:',check_haar())
    G=gl(2); subsets=[tuple(g for i,g in enumerate(G) if mask>>i&1) for mask in range(1,1<<len(G))]
    count=0
    for S in subsets:
        for T in subsets:
            test_sources(S,T,(1,),(2,)); count+=1
    print('All ordered nonempty subset pairs in GL(2,2):',count)
    rng=Random(20261128); G=gl(3)
    for i in range(24):
        S=rng.sample(G,rng.randrange(1,55)); T=rng.sample(G,rng.randrange(1,55))
        A=rng.choice(G)[:2]; B=rng.choice(G)[:2]
        test_sources(S,T,A,B)
        mu1=ratio_law(S,S); mu2=ratio_law(T,T)
        mu={g:(mu1.get(g,F(0))+2*mu2.get(g,F(0)))/3 for g in G}
        test_positive_type(mu,A,B)
    print('GL(3,2): 24 independent-source tests and 24 positive-type mixtures, ranks 1 and 2')
    print('Sharpness witness:',check_sharp(2,1))
    print('Sharpness witness:',check_sharp(3,2))
    print('Sp(4,2) order / orbit checks:',check_symplectic())
    print('PASS: exact finite checks; no claim of general formal verification.')

if __name__=='__main__': main()

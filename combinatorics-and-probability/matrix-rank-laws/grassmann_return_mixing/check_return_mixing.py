#!/usr/bin/env python3
"""Small independent tests of return_mixing.tex; not used in the proof.
Python 3.10+ and NumPy. Enumeration uses prime fields only; the proof covers prime powers.
"""
from itertools import product, combinations
from collections import Counter
from fractions import Fraction as Q
from math import prod, sqrt
from functools import lru_cache
import numpy as np


def qint(k,q):
    return (q**k-1)//(q-1)


def gb(n,r,q):
    if r<0 or r>n:
        return 0
    return prod(q**(n-i)-1 for i in range(r))//prod(q**(r-i)-1 for i in range(r))


@lru_cache(None)
def spaces(q,n,r):
    """Enumerate r-subspaces as sets of vectors via unique RREF bases."""
    result=[]
    for piv in combinations(range(n),r):
        slots=[(i,j) for i,p in enumerate(piv) for j in range(p+1,n) if j not in piv]
        for vals in product(range(q),repeat=len(slots)):
            rows=[[int(j==p) for j in range(n)] for p in piv]
            for (i,j),v in zip(slots,vals): rows[i][j]=v
            S=frozenset(tuple(sum(c[i]*rows[i][j] for i in range(r))%q for j in range(n))
                        for c in product(range(q),repeat=r))
            result.append(S)
    assert len(result)==len(set(result))==gb(n,r,q)
    return tuple(result)


def sigma_sq(q,n,r,s,i):
    return q**(i*(s-r))*gb(s-i,r-i,q)*gb(n-r-i,s-r,q)


def check_spectra():
    count=0
    for q,nmax in [(2,5),(3,4)]:
        for n in range(2,nmax+1):
            for r in range(n+1):
                X=spaces(q,n,r)
                for s in range(r,n+1):
                    Y=spaces(q,n,s)
                    T=np.array([[x<=y for x in X] for y in Y],dtype=np.int64)
                    gram=T.T@T if len(X)<=len(Y) else T@T.T
                    expected=[]
                    for i in range(min(r,n-s)+1):
                        expected += [sigma_sq(q,n,r,s,i)]*(gb(n,i,q)-gb(n,i-1,q))
                    expected += [0]*(len(gram)-len(expected))
                    # Two exact integral trace identities, plus the whole numerical spectrum.
                    assert int(np.trace(gram))==sum(expected)
                    assert int(np.sum(gram*gram))==sum(x*x for x in expected)
                    actual=np.linalg.eigvalsh(gram.astype(float))
                    np.testing.assert_allclose(actual,sorted(expected),rtol=1e-8,atol=1e-7)
                    count+=1
    print(f'PASS: {count} incidence spectra (full numerical spectrum; exact trace and squared trace)')


def transform(g,v,q):
    return tuple(sum(c*x for c,x in zip(row,v))%q for row in g)


def image(g,X,q):
    return frozenset(transform(g,v,q) for v in X)


def GL(q,n):
    vv=list(product(range(q),repeat=n))
    return [g for g in product(vv,repeat=n) if len({transform(g,v,q) for v in vv})==q**n]


def matrix_mul(g,h,q):
    return tuple(tuple(sum(g[i][k]*h[k][j] for k in range(len(g)))%q
                       for j in range(len(g))) for i in range(len(g)))


def identity(n):
    return tuple(tuple(int(i==j) for j in range(n)) for i in range(n))


def distribution_checks(q,n,group,mu,check_sharp=False):
    """Check every proper containment pair; use exact rational arithmetic."""
    assert sum(mu.values())==1 and all(v>=0 for v in mu.values())
    marg={}
    for j in range(1,n):
        for X in spaces(q,n,j):
            out=Counter()
            for g,w in mu.items():
                out[image(g,X,q)]+=w
            marg[X]=out
    count=0
    for r in range(1,n):
        for s in range(r,n):
            p=Q(gb(s,r,q),gb(n,r,q))
            ss=sigma_sq(q,n,r,s,1)
            for X in spaces(q,n,r):
                dx=marg[X][X]-Q(1,gb(n,r,q))
                assert dx>=0
                for Y in spaces(q,n,s):
                    dy=marg[Y][Y]-Q(1,gb(n,s,q))
                    assert dy>=0
                    actual=sum(w for Z,w in marg[X].items() if Z<=Y)
                    lhs=(actual-p)**2
                    rhs=ss*dx*dy
                    assert lhs<=rhs,(q,n,r,s,lhs,rhs)
                    if check_sharp: assert lhs==rhs and rhs>0
                    count+=1
    return marg,count


def nullity_checks(q,n,marg):
    """Every rectangular dimension with a<=b<n, all source/target subspaces."""
    count=0
    for a in range(1,n):
        for b in range(a,n):
            s=n-b
            for X in spaces(q,n,a):
                for Y in spaces(q,n,s):
                    def dimension(S):
                        d=0
                        while q**d<len(S): d+=1
                        assert q**d==len(S)
                        return d
                    p=[Q(0) for _ in range(a+1)]
                    p0=[Q(0) for _ in range(a+1)]
                    for Z in spaces(q,n,a):
                        k=dimension(Z&Y)
                        p[k]+=marg[X][Z]
                        p0[k]+=Q(1,gb(n,a,q))
                    moments=[sum(gb(k,r,q)*p[k] for k in range(r,a+1)) for r in range(a+1)]
                    m0=[sum(gb(k,r,q)*p0[k] for k in range(r,a+1)) for r in range(a+1)]
                    for r in range(a+1):
                        assert m0[r]==Q(gb(a,r,q)*gb(s,r,q),gb(n,r,q))
                    inv=[sum((-1)**(r-k)*q**((r-k)*(r-k-1)//2)*gb(r,k,q)*moments[r]
                             for r in range(k,a+1)) for k in range(a+1)]
                    assert inv==p
                    # Exact Gaussian inversion inequality.
                    tv=sum(abs(x-y) for x,y in zip(p,p0))/2
                    assert 2*tv<=sum(abs(moments[r]-m0[r])*prod(1+q**i for i in range(r))
                                     for r in range(1,a+1))
                    ey=gb(n,s,q)*marg[Y][Y]-1
                    bound=0.0
                    for r in range(1,min(a,s)+1):
                        subs=[J for J in spaces(q,n,r) if J<=X]
                        Er=sum(sqrt(float(gb(n,r,q)*marg[J][J]-1)) for J in subs)/len(subs)
                        gamma=prod(1-q**(-i) for i in range(1,r+1))
                        W=prod(1+q**(-i) for i in range(r))/gamma
                        bound+=q**(-s/2)*sqrt(float(ey))*W*q**(-r*r/2+r*(a-b))*Er/2
                    assert float(tv)<=bound+1e-12
                    # Uniform iid matrix law, from rank-factorization count.
                    F=lambda d,k:prod(q**d-q**i for i in range(k))
                    iid=[Q(F(a,a-k)*F(b,a-k),F(a-k,a-k)*q**(a*b)) for k in range(a+1)]
                    assert sum(iid)==1
                    tv0=sum(abs(x-y) for x,y in zip(p0,iid))/2
                    assert tv0<=Q(q**a-1,q**n*(q-1))
                    count+=1
    return count


def check_distributions():
    q,n=2,3
    group=GL(q,n)
    assert len(group)==168
    L=spaces(q,n,1)[0]
    H=[g for g in group if image(g,L,q)==L]
    t=Q(1,6)
    mu={g:(1-t)/len(group)+(t/len(H) if g in H else 0) for g in group}
    marg,count=distribution_checks(q,n,group,mu,check_sharp=True)
    Y=next(y for y in spaces(q,n,2) if L<=y)
    assert marg[L][L]==Q(2,7) and marg[Y][Y]==Q(11,63)
    assert sum(w for Z,w in marg[L].items() if Z<=Y)==Q(11,21)
    print(f'PASS: exact sharpness in all {count} containment pairs for GL(3,2); worked example verified')
    print(f'PASS: {nullity_checks(q,n,marg)} exact Gaussian inversion/rank-law checks for that law')
    # Non-subgroup convolution-square law with asymmetric, nonuniform sampling.
    support=[group[i] for i in [0,3,17,90,120]]
    eta=dict(zip(support,[Q(i,15) for i in range(1,6)]))
    e=identity(n)
    inverse={g:next(h for h in group if matrix_mul(g,h,q)==e) for g in support}
    mu2=Counter()
    for g,w in eta.items():
        for h,z in eta.items():
            mu2[matrix_mul(inverse[g],h,q)]+=w*z
    marg,count=distribution_checks(q,n,group,mu2)
    print(f'PASS: {count} exact containment checks for a nonuniform convolution-square law')
    print(f'PASS: {nullity_checks(q,n,marg)} rank-law checks for that law')
    # Inverse-symmetric but not positive type; exact minimal returns do not suffice.
    q,n=3,2
    I=identity(n);R=((0,2),(1,0));Rinv=((0,1),(2,0))
    mu3={I:Q(1,4),R:Q(3,8),Rinv:Q(3,8)}
    for X in spaces(q,n,1):
        Y=image(R,X,q)
        assert Y!=X and image(Rinv,X,q)==Y
        assert sum(w for g,w in mu3.items() if image(g,X,q)==X)==Q(1,4)
        assert sum(w for g,w in mu3.items() if image(g,X,q)==Y)==Q(3,4)
    print('PASS: exact counterexample without positive type over F_3')


def constants():
    for q in [2,3,5]:
        ans=0.5*sum(q**(-r*r/2)*prod(1+q**(-i) for i in range(r)) /
                    prod(1-q**(-i) for i in range(1,r+1)) for r in range(1,30))
        print(f'C_{q} (29 terms) = {ans:.12f}')


if __name__=='__main__':
    check_spectra()
    check_distributions()
    constants()

"""Integer-only checks for exact p-adic closed-boundary counts."""
from math import comb
from collections import Counter
from itertools import combinations_with_replacement
from random import Random

def vp(a,p):
    v=0
    while a%p==0:
        a//=p
        v+=1
    return v

def weighted_pascal(E,p,scaled_depth=1,valuation_multiplier=1):
    """Boundary by default. Scores are scaled by p-1; no floating point."""
    E=sorted(E)
    cols=list(range(E[-1]+1))
    A=[[comb(n,k) if k<=n else 0 for k in cols] for n in E]
    prev=1
    pivots=[]
    while A:
        _,_,i,k=min((valuation_multiplier*(p-1)*vp(x,p)+scaled_depth*c,-c,i,j)
                    for i,row in enumerate(A) for j,(x,c) in enumerate(zip(row,cols)) if x)
        pivots.append(cols[k])
        row=A.pop(i)
        pivot=row[k]
        cols.pop(k)
        for i,a in enumerate(A):
            new=[]
            for j,x in enumerate(a):
                if j!=k:
                    y,r=divmod(pivot*x-a[k]*row[j],prev)
                    assert r==0
                    new.append(y)
            A[i]=new
        prev=pivot
    return max(pivots)


from fractions import Fraction as Q
from math import prod,factorial

def sd(x,p):
    z=0
    while x:
        x,r=divmod(x,p); z+=r
    return z

def expected(t,p):
    B=p**4
    if p>=5 and t==B-2: return B
    if t==B-1: return B+(p>=5)
    for n in (t-1,t,t+1):
        if n<B and n>0 and vp(n,p)==3:
            return n if t==n-1 else n+1
    if vp(t,p)==2: return t
    return t-1

def witness(N,nodes,p):
    # Falling-factorial expansion of H(T)=prod(1-T/u); finite differences.
    h=len(nodes)
    assert len(set(nodes))==h and all(0<u<=N and u%p for u in nodes)
    def H(d): return prod(Q(u-d,u) for u in nodes)
    for j in range(h+1):
        e=sum((-1)**(j-i)*comb(j,i)*H(i) for i in range(j+1))/factorial(j)
        c=(-1)**j*prod(range(N-j+1,N+1))*e
        if c:
            assert (p-1)*(vp(c.numerator,p)-vp(c.denominator,p))>=p*j,(N,nodes,p,j,c)
    assert all((H(d)==0)==(d in nodes) for d in range(min(N,2*p*p)+1))
    assert all(H(d)==0 for d in nodes)

def replay():
    rng=Random(281143)
    primes=(3,5,7,11,13,17,19,23,29,31)
    pairs=high=0
    for p in primes:
        W=[(p-1)*k+sd(k,p) for k in range(p**4+2)]
        M=W[0]
        for t in range(2,p**4):
            M=max(M,W[t-1])
            K=(M-1)//(p-1)
            assert K<p**4+2
            got=max([t-1]+[k for k in range(t,K+1) if W[k]<=M])
            assert got==expected(t,p),(p,t,got,expected(t,p))
            pairs+=1; high+=max(0,K-t+1)
        B=p**4
        witness(B,[1,2] if p==3 else [1,2,3],p)
        if p>=5:
            witness(B+1,[p*p-1,2*p*p-1,(4*pow(3,-1,p*p))%(p*p)],p)
    print(f'{pairs:,} deep weights, {high:,} finite high-index comparisons, 19 terminal witnesses.')
    rows=mixed=0
    for p in (2,3,5,7):
      for b in range(1,7):
        q=p**b
        for _ in range(100):
            A=rng.sample(range(q),rng.randrange(2,min(q,20)+1))
            for a in A:
                V=sum(Q(1,p**(b-1-vp(abs(a-d),p))*(p-1)) for d in A if d!=a)
                assert V<=Q(len(A)-1,p-1) and V<=Q(len(A),2)
                rows+=1
      for b in (1,2,3):
        q=p**b
        for _ in range(16):
            t=rng.randrange(2,11)
            E=rng.sample(range(min(2*q+3,147)),t) if 2*q+3>=t else rng.sample(range(t+8),t)
            N=weighted_pascal(E,p,1,p**(b-1))
            if p==2:
                W=[k+sd(k,p) for k in range(t+6)]
                M=max(W[:t]); F=max([t-1]+[k for k in range(t,M) if W[k]<=M]); assert M<len(W)
            else: F=expected(t,p)
            assert N<=q*F and (N<q*(t-1) or N%q==0),(p,b,t,E,N)
            mixed+=1
    for p in (2,3,5):
        q=p**3; t=p*p+1
        E=[a+q*(a%3) for a in range(t)]
        N=weighted_pascal(E,p,1,p*p)
        assert N<=q*(t-1) and (N<q*(t-1) or N%q==0)
        mixed+=1
    print(f'{rows:,} Vandermonde row bounds and {mixed} exact mixed-support Pascal tests.')

if __name__=='__main__': replay()

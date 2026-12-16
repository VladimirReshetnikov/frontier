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


def sd(x,p):
    z=0
    while x:
        x,r=divmod(x,p); z+=r
    return z

def deep_exact_in_range(p,t):
    if t%p**2==0: return t
    if p>2 and t==p**3-1: return p**3
    return t-1

def replay():
    pairs=high=0
    for p in (2,3,5,7,11,13,17,19,23,29,31):
        W=[(p-1)*k+sd(k,p) for k in range(p**3+1)]
        M=W[0]
        for t in range(2,p**3):
            M=max(M,W[t-1])
            kmax=(M-1)//(p-1)
            assert kmax<=p**3
            candidates=[k for k in range(t,kmax+1) if W[k]<=M]
            assert max([t-1]+candidates)==deep_exact_in_range(p,t),(p,t)
            pairs+=1; high+=max(0,kmax-t+1)
    print(f'{pairs:,} exact deep-weight pairs; {high:,} high-weight comparisons.')
    tests=0
    rng=Random(281121)
    for p in (2,3,5,7):
        for b in (1,2):
            q=p**b
            for k in range(1,q+1):
                order=q*(p-1)*vp(comb(q,k),p)+p*k
                assert order>=p*q and (order==p*q)==(k in (q//p,q))
                tests+=1
            for t in range(2,min(p**3,13)):
                for _ in range(2):
                    Q=rng.sample(range(t+3),t)
                    E=rng.sample(range(t+7),t)
                    expected=deep_exact_in_range(p,t)
                    # For r_b, the integer score is (q/p)(p-1)*v_p + k.
                    # Below, the independently scaled helper uses only
                    # divisible scores, so use the custom score function.
                    assert boundary(E,p,b)<=q*expected
                    assert boundary([q*k for k in Q],p,b)==q*weighted_pascal(Q,p,p)
                    tests+=2
    print(f'{tests} exact power-map coefficient checks and Pascal comparisons.')

def boundary(E,p,b):
    return weighted_pascal(E,p,1,p**(b-1))

if __name__=='__main__':
    replay()

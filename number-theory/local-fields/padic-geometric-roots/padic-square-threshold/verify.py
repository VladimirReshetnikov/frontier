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

def weighted_pascal(E,p,scaled_depth=1):
    """Boundary by default. Scores are scaled by p-1; no floating point."""
    E=sorted(E)
    cols=list(range(E[-1]+1))
    A=[[comb(n,k) if k<=n else 0 for k in cols] for n in E]
    prev=1
    pivots=[]
    while A:
        _,_,i,k=min(((p-1)*vp(x,p)+scaled_depth*c,-c,i,j)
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
    return set(pivots)


def replay():
    arithmetic=0
    for p in (2,3,5,7,11,13,17,19,23,29,31,37,41,43,47):
        for j in range(p*p-1):
            v=0
            for d in range(1,3*p+1):
                v+=vp(j+d,p)
                order=p*d-(p-1)*v
                lo=1 if d==1 else (2 if d==2 and j==p*p-2 else p)
                assert order>=lo,(p,j,d,order)
                arithmetic+=1
    rng=Random(281128)
    pure=mixed=threshold=0
    for p in (2,3,5,7):
        n=p*p
        for t in (n-2,n-1,n,n+1):
            for reps in range(4 if p<=5 else 2):
                Q=sorted(rng.sample(range(t+1+reps),t))
                S=weighted_pascal(Q,p,p)
                if t<n:
                    assert S==set(range(t)),(p,t,Q,S)
                elif t==n:
                    assert S==set(range(n-1))|{n if sum(Q)%p else n-1},(p,t,Q,S)
                else:
                    assert max(S)<=n,(p,t,Q,S)
                pure+=1
            for _ in range(10 if p<=5 else 4):
                E=rng.sample(range(2*t),t)
                cap=p*(t-1)
                assert max(weighted_pascal(E,p))<=cap,(p,t,E)
                mixed+=1
        for t in (n-1,n,n+1):
            for m in sorted({t-1,t-2,max(t-p+1,2)}):
                if t-m>p-1: continue
                E=[p*j for j in range(m)]+list(range(1,t-m+1))
                assert max(weighted_pascal(E,p))<=p*(t-1),(p,t,E)
                mixed+=1
        for q in (1,n//2,n,n+1):
            E=[p*j for j in range(n)]+[p*q+1]
            assert max(weighted_pascal(E,p))<=p*n
            mixed+=1
        for t in (n-1,n,n+1):
            Q=list(range(t)) if t!=n else list(range(n-1))+[n]
            assert max(weighted_pascal(Q,p,p))=={n-1:n-2,n:n,n+1:n}[t]
            threshold+=1
    print(f'{arithmetic:,} valuation inequalities, {pure} pure spectra, '
          f'{mixed} mixed-support upper bounds and {threshold} equality witnesses.')
if __name__=='__main__':
    replay()

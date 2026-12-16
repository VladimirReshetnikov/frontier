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



if __name__=='__main__':
    for c in range(35):
        E=[2*j for j in range(34-c)]+[2*j+1 for j in range(c)]
        assert (weighted_pascal(E,2,2)==34)==(c%4==3),(c,E)
    print('35 exact Pascal checks of the binary 34-term recovery rule.')

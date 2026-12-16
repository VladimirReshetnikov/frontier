"""Exact integer spot checks. The proof does not use finite sampling."""
from itertools import combinations_with_replacement

def mul(A, B):
    C = [0]*(len(A)+len(B)-1)
    for i,a in enumerate(A):
        for j,b in enumerate(B): C[i+j] += a*b
    return C

B=[25,4,6,100,73]
assert all(a <= 29*b for a,b in zip(mul(B,[0,1,1,0]),mul(B,[1,0,0,1])))
count=0
for r in range(1,81):
    k=40*r
    P=B
    for _ in range(r-1): P=mul(P,[k,-1,-1,k])
    assert min(P)>0 and len(P)==3*r+2
    count+=1
print(f"Strict below-transition coefficient checks: {count} ranks.")
count=0
for r in range(1,6):
    for vals in combinations_with_replacement(range(12),r):
        k=(sum(vals)+10)//11
        P=[1]
        for a in vals: P=mul(P,[11,-a,11])
        for _ in range(k): P=mul(P,[1,1])
        assert min(P)>=0
        count+=1
print(f"Budget lemma denominator-11 checks: {count} multisets.")

#!/usr/bin/env python3
"""Independent check of the two witness residues and all short integer shifts."""
import json
from itertools import product
from pathlib import Path

root = Path(__file__).resolve().parent
H = list(map(int,json.loads((root/'class-polynomial.json').read_text())))
def bareiss(columns):
    a=[list(c) for c in columns]
    prev, sign=1,1
    for k in range(5):
        j=next((j for j in range(k,6) if a[j][k]),None)
        if j is None:
            return 0
        if j!=k:
            a[k],a[j]=a[j],a[k]
            sign=-sign
        pivot=a[k][k]
        for i in range(k+1,6):
            for j in range(k+1,6):
                a[i][j]=(a[i][j]*pivot-a[i][k]*a[k][j])//prev
            a[i][k]=0
        prev=pivot
    return sign*a[-1][-1]

base=(1,0,0,0,0,0)
Y=[a//3**(6-i) for i,a in enumerate(H)]
def power(n,h,m):
    def mul(a,b):
        temp=[0]*11
        for i,x in enumerate(a):
            for j,y in enumerate(b):
                temp[i+j]+=x*y
        for k in range(10,5,-1):
            for i,c in enumerate(h[:-1]):
                temp[k-6+i]-=temp[k]*c
        return tuple(x%m for x in temp[:6])
    a,b=base,(0,1,0,0,0,0)
    while n:
        if n&1:
            a=mul(a,b)
        b=mul(b,b)
        n//=2
    return a

def vp3(n):
    k=0
    while n and n%3==0:
        k+=1;n//=3
    return k

for T in (7801549968,655950067):
    e=[0,1,2,T,T+3,T+6]
    extra=sum(vp3((v-u)//3) for j,v in enumerate(e) for u in e[:j] if (v-u)%3==0)
    M=3**(26+extra)
    assert bareiss([power(n,Y,M) for n in e])%M==0
print('Both root residues pass independent 21-digit normalized checks.')

P,Q=1000003,1000033
tables=[]
for m in (P,Q):
    a=base
    out=[a]
    for n in range(1416):
        a=tuple((u-a[5]*h)%m for u,h in zip((0,)+a[:5],H))
        out.append(a)
    tables.append(out)
total, duplicates=0,0
for T in range(-1410,1411):
    e=[0,1,2,T,T+3,T+6]
    if len(set(e))<6:
        duplicates+=1
        continue
    k=min(e)
    assert any(bareiss([table[n-k] for n in e])%m for table,m in zip(tables,(P,Q)))
    total+=1
assert (total,duplicates)==(2812,9)
print(f'Independent Bareiss determinants check all {total:,} distinct finite shifts.')

for size,expected in ((1,[4401,2160]),(2,[4563,1998]),(3,[4887,1566,108])):
    counts=[0]*len(expected)
    for u in product(range(9),repeat=4):
        a=(0,)+u[:size-1]
        b=(0,)+u[size-1:]
        surviving=0
        for t in range(3):
            e=a+tuple(x+t for x in b)
            occ=[sum(x%3==r for x in e) for r in range(3)]
            if sorted(occ)!=[1,1,4]:
                continue
            s=2-occ.index(4)
            # Use nonnegative representatives of the rotation.
            e=tuple(x+s%3 for x in e)
            xs=[(x//3,x%3) for x in e]
            weights=[(2,3,1)[r] for x,r in xs]
            const=7+sum(w*x for w,(x,r) in zip(weights,xs))
            slope=sum(weights[size:])
            if slope%3 or const%3==0:
                surviving+=1
        counts[surviving]+=1
    assert counts==expected
print('Verified the local phase counts for all 19,683 anchored shapes.')

from math import comb
B=64
m=comb(B,3)
s1=B*(B+1)//2
s2=B*(B+1)*(2*B+1)//6
u1=m+comb(B-1,2)*s1
u2=m+comb(B-1,2)*(2*s1+s2)+(B-2)*(s1*s1-s2)
nominal=(1<<80)*(B*u2+2*u1*s1+m*s2)+m*(s1-769*B)
assert nominal==59615570079428965016457465826486272
print(f'Closed combinatorial moment check of {nominal:,} nominal quartet-pair gaps.')

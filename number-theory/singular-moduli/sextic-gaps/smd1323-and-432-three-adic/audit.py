"""Independent determinant audit and count for the span certificate at -1323."""
from collections import Counter
from math import comb,isqrt
import json
from pathlib import Path
W=768
P,Q=1000003,1000033
assert all(p%i for p in (P,Q) for i in range(2,isqrt(p)+1))
H=[-72439556854674001987775810026867243692368764040380416000000000000000000,
160646066542491131624777841902946733373266611306233856000000000000000,
24790720034570729021150166040824934325726349537312768000000000000000,
4449399299679990355983977223021057142086975948324864000000000000,
-13649922805621928254271947049916308437038520074240000000,
42320664238412524773562978234934635103614353408000,1]
assert all(v%3**(6-i)==0 for i,v in enumerate(H))
H=[v//3**(6-i) for i,v in enumerate(H)]
def powers(p):
    C=[[1,0,0,0,0,0]]
    for i in range(2*W):
        a=C[-1]
        C.append([((a[k-1] if k else 0)-H[k]*a[-1])%p for k in range(6)])
    return C
def det(B,E,p):
    A=[B[j].copy() for j in E];v=1
    for k in range(6):
        j=next((j for j in range(k,6) if A[j][k]),None)
        if j is None:return 0
        if j!=k:A[k],A[j]=A[j],A[k];v=-v
        w=A[k][k];v=v*w%p;t=pow(w,-1,p)
        for j in range(k+1,6):
            q=A[j][k]*t%p
            if q:
                for h in range(k+1,6):A[j][h]=(A[j][h]-q*A[k][h])%p
    return v
A,B=powers(P),powers(Q)
seen=set()
for row in Path('exceptions.txt').read_text().splitlines():
    u,v,d,n,m=map(int,row.split())
    assert 1<=u<v<d<=W//3 and 3*d-W<=n<m<=W and m-n<=W
    r=n%3
    assert r in (1,2) and m%3==r and (u+v+d+(m-r)//3+(n-r)//3)%3==1
    E=(W,W+3*u,W+3*v,W+3*d,W+n,W+m)
    assert E not in seen
    assert det(A,E,P)==0 and det(B,E,Q)!=0
    seen.add(E)
w,shapes,projections,zeros,fallback=map(int,Path('span.txt').read_text().split())
assert w==W and shapes==comb(W//3,3) and fallback==len(seen)
assert projections==sum(comb(d-1,2)*2*(2*W//3-d) for d in range(3,W//3+1))
def num(a,b,r):return (b-r)//3-(a-1-r)//3
N=0
for d in range(3,W//3+1):
    U=[num(1,d-1,r) for r in range(3)]
    s=Counter()
    for p in range(3):
        for q in range(p,3):
            s[(p+q)%3]+=comb(U[p],2) if p==q else U[p]*U[q]
    lower,upper=d-W//3,W//3-1
    for q1 in range(lower,upper):
        high=min(q1+W//3,upper)
        for a,m in s.items():N+=2*m*num(q1+1,high,(1-a-d-q1)%3)
print(f"{N} residue-compatible supports by independent combinatorial count.")
print(f"{fallback} first-prime exceptions independently resolved over {Q}.")

from itertools import product
def fails3(ee):
    r=Counter(x%3 for x in ee)
    if sorted(r.values()) != [2,4]:return False
    missing=(set(range(3))-r.keys()).pop()
    minor=next(k for k,v in r.items() if v==2)
    return (sum(ee)-6*missing-(minor-missing)%3)%9==0
def fails2(ee):
    r=Counter(x%2 for x in ee)
    if sorted(r.values()) != [1,5]:return False
    major=next(k for k,v in r.items() if v==5)
    return sum(ee)%4==3-2*major
for M,fn,n in [(9,fails3,2430),(4,fails2,96)]:
    count=sum(fn((0,)+q) for q in product(range(M),repeat=5))
    assert count==n
    print(f"Anchored residue audit modulo {M}: {count}/{M**5} failures.")

"""Independent combinatorial count, direct modular determinants, and residue audit."""
from collections import Counter
from itertools import product
from math import comb,isqrt
import sys,re,json
from pathlib import Path
W=int(sys.argv[1]) if len(sys.argv)>1 else 768
P,Q=1000003,1000033
assert all(p%i for p in (P,Q) for i in range(2,isqrt(p)+1))
src=Path('replay.js').read_text()
H=list(map(int,json.loads(re.search(r'const Hcoeffs=(\[.*?\]);',src).group(1))))
assert all(v%3**(6-i)==0 for i,v in enumerate(H))
H=[v//3**(6-i) for i,v in enumerate(H)]
def powers(p):
    C=[[1,0,0,0,0,0]]
    for i in range(2*W+2):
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
    assert 1<=u<v<d<=W//3 and 2+3*d-W<=n<=2+W and 2+3*d-W<=m<=2+W and abs(m-n)<=W
    assert n%9==3*(1+u+v+d)%9 and m%3==1
    E=(W+2,W+2+3*u,W+2+3*v,W+2+3*d,W+n,W+m)
    assert E not in seen and det(A,E,P)==0 and det(B,E,Q)!=0
    seen.add(E)
w,shapes,projections,zeros,fallback=map(int,Path('span.txt').read_text().split())
assert w==W and shapes==comb(W//3,3) and fallback==len(seen)
def num(a,b,r,k):return (b-r)//k-(a-1-r)//k if a<=b else 0
N=0; J=0
for d in range(3,W//3+1):
    U=[num(1,d-1,r,3) for r in range(3)]
    s=Counter()
    for p in range(3):
        for q in range(p,3):
            s[(1+p+q+d)%3]+=comb(U[p],2) if p==q else U[p]*U[q]
    lo,hi=2+3*d-W,2+W
    for a,weight in s.items():
        J+=weight*(num(lo,hi,3*a,9)+num(lo,hi,1,3))
        for n in range(lo+(3*a-lo)%9,hi+1,9):
            N+=weight*num(max(lo,n-W),min(hi,n+W),1,3)
assert J==projections
print(f"{N} residue-compatible supports by independent combinatorial count.")
print(f"{fallback} first-prime exceptions independently resolved over {Q}.")
def fail(ee):
    r=Counter(x%3 for x in ee)
    if sorted(r.values())!=[1,1,4]:return False
    major=next(k for k,v in r.items() if v==4)
    yy=[x+2-major for x in ee]
    return (next(x for x in yy if x%3==0)-sum(x for x in yy if x%3==2)-4)%9==0
count=sum(fail((0,)+q) for q in product(range(9),repeat=5))
assert count==2430
print(f"Anchored residue audit modulo 9: {count}/{9**5} failures.")

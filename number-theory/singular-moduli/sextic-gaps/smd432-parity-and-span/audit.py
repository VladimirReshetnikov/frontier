"""Independent counts and modular determinants for second-prime exceptions."""
from math import comb, isqrt
from collections import Counter
import sys,re
W=int(sys.argv[1]) if len(sys.argv)>1 else 512
H=[42889619864187195342544128412237640625000000000000,
3869372376492639837782614434923625000000000000,
34904627315764077727184412247908187500000000,
1007059405271040783775694468925000000000,
280179539493990596285512318134750000,
-22804995243537595825782822000,1]
H=[v//4**(6-i) for i,v in enumerate(H)]
P,Q=1000003,1000033
assert all(p%i for p in (P,Q) for i in range(2,isqrt(p)+1))
def powers(mod,N):
    C=[[1,0,0,0,0,0]]
    for _ in range(N):
        x=C[-1]
        C.append([((x[i-1] if i else 0)-x[-1]*H[i])%mod for i in range(6)])
    return C
def determinant(E,C,p):
    A=[C[j].copy() for j in E]
    z=1
    for k in range(6):
        i=next((i for i in range(k,6) if A[i][k]),None)
        if i is None:return 0
        if i!=k:A[i],A[k]=A[k],A[i]; z=-z
        u=A[k][k]
        z=z*u%p
        inv=pow(u,-1,p)
        for j in range(k+1,6):
            v=A[j][k]*inv%p
            if v:
                for t in range(k,6):A[j][t]=(A[j][t]-v*A[k][t])%p
    return z
A,B=powers(P,2*W),powers(Q,2*W)
num=0; seen=set()
for line in open("exceptions.txt"):
    u,v,c,d,n=map(int,line.split())
    assert 0<u<v<c<d<=W//2 and 2*d-W<=n<=W and n%4==1+2*((1+u+v+c+d)&1)
    e=(W,W+2*u,W+2*v,W+2*c,W+2*d,W+n)
    assert e not in seen
    seen.add(e)
    assert not determinant(e,A,P) and determinant(e,B,Q)
    num+=1
# Boundary formula counts odd singleton candidates by their quotient parity,
# with the triples u<v<c chosen using parity counts only.
N=0
for d in range(4,W//2+1):
    even=(d-1)//2
    odd=(d-1)-even
    qs=Counter(q%2 for q in range(d-W//2,W//2))
    for j in range(4):
        N+=comb(odd,j)*comb(even,3-j)*qs[(1+d+j)%2]
a,b,c,m=map(int,re.findall(r'\d+',open("span.txt").read()))
assert (a,b,c,m)==(W,comb(W//2,4),N,num)
print(f"Independent count: {N} candidates; all {num} fallback determinants checked over both primes.")

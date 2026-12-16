"""Independent integer verification of order counts, translations and power polynomials."""
from collections import Counter
from math import gcd, isqrt, comb
import json
from pathlib import Path
J=json.loads(Path("census.json").read_text())
P={int(d):list(map(int,h)) for d,h in json.loads(Path("polynomials.json").read_text()).items()}
def forms(d):
    return [(a,b,(d+b*b)//(4*a)) for b in range(-isqrt(d//3),isqrt(d//3)+1)
            for a in range(max(1,abs(b)),isqrt((d+b*b)//4)+1)
            if (d+b*b)%(4*a)==0 and gcd(gcd(a,b),(d+b*b)//(4*a))==1
            and (b>=0 or (a!=-b and 4*a*a!=d+b*b))]
def sf(n): return all(n%(p*p) for p in range(2,isqrt(n)+1))
def fund(d): return (d%4==3 and sf(d)) or (d%4==0 and d//4%4 in (1,2) and sf(d//4))
def prime(p): return p>=2 and all(p%i for i in range(2,isqrt(p)+1))
def sym(d,p):
    if d%p==0:return 0
    if p==2:return 1 if d%8 in (1,7) else -1
    return 1 if pow(d%p,(p-1)//2,p)==1 else -1
def shift(H,a):
    out=[H[-1]]
    for b in H[-2::-1]:
        out=[a*out[0]+b]+[a*y+x for x,y in zip(out,out[1:])]+[out[-1]]
    return out
def vp(x,p):
    if not x:return 999
    c=0
    while x%p==0:x//=p;c+=1
    return c
F=Counter(); easy=set(); allsix=set()
for d in range(3,3764):
    if not fund(d):continue
    h=len(forms(d))
    if h not in (1,2,3,6):continue
    F[h]+=1
    for f in range(1,649):
        unit=3 if d==3 and f>1 else 2 if d==4 and f>1 else 1
        r,s=h*f,unit
        for p in range(2,f+1):
            if f%p==0 and prime(p):r*=p-sym(-d,p);s*=p
        if r!=6*s:continue
        D=d*f*f
        assert len(forms(D))==6
        allsix.add(D)
        if (f%7!=0 and sym(-d,7)==-1) or (f%13!=0 and sym(-d,13)!=1):
            easy.add(D)
assert dict(F)=={1:9,2:18,3:16,6:51}
assert len(allsix)==101 and len(easy)==82
assert allsix-easy==set(P)
assert set(P)==set(J["existing"])|set(map(int,J["ramifiedSeven"]))|set(J["unsettled"])
for D,V in J["ramifiedSeven"].items():
    T=shift(P[int(D)],1728)
    assert [vp(x,7) for x in T]==V
    assert all(t%7**(6-i)==0 for i,t in enumerate(T))
def power_pol(H,m):
    # Trace multiplication by powers of Y in the quotient algebra.
    col=[1,0,0,0,0,0]
    V=[col]
    for j in range(1,6*m+6):
        col=[(col[i-1] if i else 0)-col[-1]*H[i] for i in range(6)]
        V.append(col)
    traces=[0]+[sum(V[j*m+i][i] for i in range(6)) for j in range(1,7)]
    C=[1]
    for j in range(1,7):
        q,r=divmod(-sum(C[j-k]*traces[k] for k in range(1,j+1)),j)
        assert not r
        C.append(q)
    return C[::-1]
def sfmod(poly,p):
    def clean(a):
        a=[x%p for x in a]
        while a and a[-1]==0:a.pop()
        return a
    A,B=clean(poly),clean([i*t for i,t in enumerate(poly)][1:])
    while B:
        while len(A)>=len(B):
            t=A[-1]*pow(B[-1],-1,p)%p
            k=len(A)-len(B)
            for i,v in enumerate(B):A[i+k]=(A[i+k]-t*v)%p
            A=clean(A)
        A,B=B,A
    return len(A)==1
for row in J["powered"]:
    D=row["disc"]
    for state in row["states"]:
        m,a,V,r,p,w=(state[k] for k in ["m","a","V","depth","p","w"])
        assert all(x%p**(w*(6-i))==0 for i,x in enumerate(P[D]))
        H=[x//p**(w*(6-i)) for i,x in enumerate(P[D])]
        T=power_pol(H,m)
        ell=next(q for q in range(2,257) if prime(q) and sfmod(T,q))
        assert [vp(x,p) for x in shift(T,a)]==V
        assert all(v>=r*(6-i) for i,v in enumerate(V))
        assert p!=3 or V[5]>=2
        print(-D,m,p,a,"square-free modulo",ell)
print("Verified all 101 orders, 82 general cases, all three new disks and every powered row.")

# At p>=5 every positive-depth full disk can be recentered at the trace mean.
from fractions import Fraction
remaining={87:{5:-1},339:{},348:{5:0},432:{5:0},675:{5:Fraction(-1,2)},1323:{5:0,7:Fraction(1,6)}}
for D in J["unsettled"]:
    H=P[D]
    a=-H[5]
    C=shift([h*6**(6-i) for i,h in enumerate(H)],a)
    g=gcd(*C[:-1]); fac={}
    for p in (2,3,5,7):
        k=vp(g,p)
        if k:fac[p]=k
        g//=p**k
    assert g==1
    assert {p:min(Fraction(vp(h,p),6-i) for i,h in enumerate(C[:-1]) if h)-vp(a,p)
            for p in fac if p>=5}==remaining[D]
    print("Full disks at p>=5:",-D,fac,remaining[D])

z=Fraction(11487,10000)
assert z**5>2 and z**4<2
C=5*z**17
for k,w in enumerate([4,7,11,13],1):
    n=k.bit_length()-1
    b=Fraction(k,2**(n+1))
    a=z**k/2
    C*=z**(w+k*n)*(1-b+b*a/(1-a))
assert C<710000
print("Uniform determinant tail bound: < 710000 * 2^(-K/5).")

def differences(H):
    # Power sums over ordered pairs, except diagonal; diagonal contributes zero.
    S=[6]
    for j in range(1,31):
        S.append(-sum(H[6-k]*(k if j==k else S[j-k]) for k in range(1,min(j,6)+1)))
    U=[30]+[sum((-1)**k*comb(j,k)*S[k]*S[j-k] for k in range(j+1)) for j in range(1,31)]
    C=[1]
    for j in range(1,31):
        q,r=divmod(-sum(C[j-k]*U[k] for k in range(1,j+1)),j)
        assert not r
        C.append(q)
    assert C[-1] and all(C[j]==0 for j in range(1,31,2))
    return C[::-1]
for D in J["unsettled"]:
    H=P[D]
    C=differences(H)
    result=[]
    for p in (2,3):
        w=Fraction(vp(H[0],p),6)
        if any(vp(h,p)<w*(6-j) for j,h in enumerate(H) if h):
            result.append("unequal root valuations")
        else:
            d=min(Fraction(vp(h,p),30-j) for j,h in enumerate(C[:-1]) if h)
            result.append(str(d-w))
    print("Exact relative full disk depths at 2 and 3:",-D,*result)

import csv
with open("orders.csv","w",newline="") as fp:
    out=csv.writer(fp)
    out.writerow(["discriminant","certificate"])
    for D in sorted(allsix):
        label=("general supersingular disk" if D in easy else
               "prior exact disk" if D in J["existing"] else
               "new depth-one disk at 7" if str(D) in J["ramifiedSeven"] else
               "not resolved by the census")
        out.writerow([-D,label])
U={row["precision"]: Fraction(int(row["numerator"]),int(row["denominator"]))
   for row in map(json.loads,Path("tails.jsonl").read_text().splitlines()[1:])}
assert U[195]<Fraction("9.73726e-7") and U[295]<Fraction("9.49918e-13")

"""Independent checks using Python pow, factorial valuations and reduced forms."""
import json
from pathlib import Path
from math import isqrt, gcd
a=json.loads(Path("results.json").read_text())

def v_fact(n,p):
    v=0
    while n:
        n//=p
        v+=n
    return v

def forms(D):
    return [(a,b,c) for a in range(1,isqrt(D//3)+1) for b in range(-a,a+1)
            if (D+b*b)%(4*a)==0 for c in [(D+b*b)//(4*a)]
            if c>=a and not (b<0 and (a==c or a==-b)) and gcd(gcd(a,b),c)==1]

def cut(t, W, mult, scale):
    w=lambda n: mult*n-scale*v_fact(n,7)
    left=[(w(n),n-t) for n in range(max(t-W,0),t)]
    right=[(w(n),n-t) for n in range(t,t+W)]
    l,r=max(x for x,_ in left),min(x for x,_ in right)
    return r-l,[n for x,n in left if x==l],[n for x,n in right if x==r]

old=None
for row in a["ladder"]:
    s,k=row["s"],int(row["k"])
    P=7**(2*s)
    R=(P-5)//4
    order=3*P//7
    assert 0<=k<order and pow(2,k,P)==R and pow(2,order//7 if s>1 else 3,P)!=1
    if old is not None:
        h,L=old
        hits=[x for x in range(h,order,L) if pow(2,x,P)==R]
        assert hits==[k]
    old=k,order
    assert all(min(n,P-n)>=R for n in (R,2*R,3*R))
    if s>=2:
        assert 27*(P//7)+59<20*R

for row in a["concrete"]:
    t=1<<int(row["k"])
    for i,(x,certificate) in enumerate(zip((t,2*t,3*t),row["checks"])):
        gap,L,R=cut(x,int(certificate["W"]),1,1)
        assert gap==1 and L==([-2,-1] if i==1 else [-1]) and R==[0]
        assert certificate["gap"]=="6"
D=23*512**2
F=forms(D)
assert len(F)==768 and (1,0,D//4) in F and (3,2,(D+4)//12) in F
assert forms(23)==[(1,1,6),(2,-1,3),(2,1,3)]
for item in a["ramified"]:
    l,t,d=map(int,(item["l"],item["relativeDegree"],item["coefficientDegree"]))
    assert l-1==t*d and l%7 in (1,2,4) and all(l%k for k in range(2,isqrt(l)+1))
    assert int(item["discriminant"])==-7*l*l and int(item["support"])==t+1
    assert cut(t,int(item["cut"]["W"]),1,2)[0]>0
print("20 independent two-digit lifts; 6 exact cut margins and extremizers;")
print("768 reduced forms at conductor 512; 3 trial-division and half-depth certificates.")

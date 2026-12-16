"""Independent factorial-valuation radii, rational intervals and CM forms."""
import csv, json
from fractions import Fraction as F
from math import gcd, isqrt
from pathlib import Path

res=json.loads(Path("results.json").read_text())
rows=list(csv.DictReader(Path("layers.csv").open()))
assert [int(row["level"]) for row in rows]==list(range(1,101))
values={k:[] for k in rows[0] if k!="level"}
for row in rows:
    for key in values:
        values[key].append(int(row[key]))

def v_fact(n,p):
    r=0
    while n:
        n//=p
        r+=n
    return r

def stable(lo,hi,key):
    s=10**50
    lower=(lo*s).numerator//(lo*s).denominator
    upper=(hi*s).numerator//(hi*s).denominator
    assert lower==upper
    assert res["mainValues"][key]["prefix"]=="0."+str(lower).zfill(50)

def badlist(n,p,r,positive=True):
    return any((n>=p**a and n%p**a<=R) or (not positive and n%p**a<=R)
               or p**a-n%p**a<=R for a,R in enumerate(r,1))

cuts={}
for p,v,depth,key in [(7,1,"1","inert7"),(7,2,"_half","ramified7"),(13,1,"1","inert13")]:
    R=values[f"radius_p{p}_depth{depth}"]
    ds=values[f"scalar_new_p{p}_depth{depth}"]
    for a,r in enumerate(R,1):
        assert r==max(n for n in range(2*v*a+1) if n-v*v_fact(n,p)<=v*a-1)
        prev=max(0,R[a-2]) if a>1 else 0
        newly=sum(not badlist(j,p,R[:a-1]) for j in range(prev+1,r+1))
        assert ds[a-1]==2*newly+(a==1)
    hi=1-sum(F(c,p**a) for a,c in enumerate(ds,1))
    lo=hi-F(2*v,(p-1)*p**100)
    stable(lo,hi,key)
    cuts[p,v]=(lo,hi)

power={}
for p,o,key in [(7,3,"powersAt7"),(13,12,"powersAt13")]:
    R=values[f"radius_p{p}_depth1"]
    C=[values[f"powers_new_p{p}_k{k}"] for k in range(3)]
    assert [sum(v) for v in zip(*C)]==values[f"powers_new_p{p}"]
    cl={pow(2,j,p):j%3 for j in range(o)}
    for a,rad in enumerate(R,1):
        Q=p**a
        layer=set()
        for lam in (1,2,3):
            for j in range((R[a-2] if a>1 else 0)+1,rad+1):
                for sign in (-1,1):
                    x=(sign*j*pow(lam,-1,Q))%Q
                    if x%p in cl and not any(badlist(l*x,p,R[:a-1],False) for l in (1,2,3)):
                        layer.add(x)
        assert [sum(cl[x%p]==k for x in layer) for k in range(3)]==[v[a-1] for v in C]
    lo=[sum(F(c,(o//3)*p**j) for j,c in enumerate(ds)) for ds in C]
    hi=[x+F(6,(p-1)*(o//3)*p**99) for x in lo]
    stable(1-sum(hi)/3,1-sum(lo)/3,key)
    power[p]=(lo,hi)

a,b=power[7],power[13]
cross=lambda A,B:sum(x*y for x,y in zip(A,B))/3
stable(1-cross(a[1],b[1]),1-cross(a[0],b[0]),"either")
stable(cross([1-x for x in a[1]],[1-x for x in b[1]]),
       cross([1-x for x in a[0]],[1-x for x in b[0]]),"both")

def forms(D):
    return [(a,b,c) for a in range(1,isqrt(D//3)+1) for b in range(-a,a+1)
            if (D+b*b)%(4*a)==0 for c in [(D+b*b)//(4*a)]
            if c>=a and not (b<0 and (a==c or a==-b)) and gcd(gcd(a,b),c)==1]

D=31*32**2
G=forms(D)
assert len(G)==48 and (1,0,D//4) in G and (5,4,1588) in G
assert len(forms(23))==len(forms(31))==3
w=lambda n,p:n-v_fact(n,p)
for d in (16,32,48):
    assert max(w(i,13) for i in range(d)) < min(w(i,13) for i in range(d,3*d))
assert w(49,7)<=w(47,7)
assert F(14,6*7**43)<F(1069,10**39)
print("CSV radii and residues verified through level 100; four density prefixes agree.")
print("Conductor 32: 48 forms, both witnesses, three passing cuts at 13 and the failed cut at 7.")

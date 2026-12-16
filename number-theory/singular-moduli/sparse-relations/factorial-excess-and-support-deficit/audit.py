"""Independent centered factorial-weight audit of the conductor deficits and peak counts."""
from pathlib import Path
from math import comb

def val(n,p):
    a=0
    while n and n%p==0:
        a+=1
        n//=p
    return a

def capacity_inverse(d,p):
    n,L=d,0
    while n:
        n//=p
        L+=1
    W=(p-1)*L//(p-2)+1
    start=max(0,d-W)
    w=[0]
    for n in range(start+1,d+W):
        w.append(w[-1]+1-val(n,p))
    floor=min(w[d-start:])
    first=start+next(i for i,x in enumerate(w) if x>=floor)
    return d-first

data={}
for k in list(range(257))+[1024]:
    for p in (7,13):
        data[k,p]=tuple(capacity_inverse(m*(1<<k),p) for m in (1,2,3))
assert next(k for k in range(257) if all(any(data[k,p]) for p in (7,13)))==188
assert data[188,7]==(0,2,0) and data[188,13]==(0,0,2)
for line in Path("results.txt").read_text().splitlines():
    if line.startswith("example,"):
        k,p,*v=map(int,line.split(",")[1:])
        assert data[k,p]==tuple(v)

peak_count=0
for p,u,v in [(7,1,1),(13,1,1),(7,1,2),(3,1,1),(5,1,2),(7,1,3)]:
    prev=-1
    for a in range(1,71):
        w=[0]
        for n in range(1,2*v*a+1):
            w.append(w[-1]+u-v*val(n,p))
        R=max((i for i,x in enumerate(w) if x<=a*v-u),default=-1)
        if R<=prev:
            continue
        budget=a*v-u-w[R]
        B=[x for x in range(R+1) if w[x]+w[R-x]<=a*v-u]
        assert B==[x for x in range(R+1) if v*val(comb(R,x),p)<=budget]
        if budget<v:
            n=R
            predicted=1
            while n:
                predicted*=1+n%p
                n//=p
            assert len(B)==predicted
        prev=R
        peak_count+=1
print("1,548 direct factorial windows checked; first common miss k=188.")
print(f"{peak_count} new radius peaks independently checked by binomial valuations.")

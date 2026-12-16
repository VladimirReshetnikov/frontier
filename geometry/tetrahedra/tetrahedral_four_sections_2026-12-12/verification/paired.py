"""Verify the two systems of section inequalities by rational arithmetic.

The input table specifies only subdivision choices and multipliers.
Run with python3 paired.py in this directory. Requires audit.py.
"""
from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from audit import edge, pairs, indices

if not __debug__:
    raise RuntimeError("This program requires assertions")
mu=F(9999,10000)
height=F(60001,10000)
threshold=F(121,50)
cut=F(87,50)
upper=F(54,25)
limit=F(47,25)
den=10**12

@lru_cache(None)
def thirdroot(x):
    a,b=0,10*den
    assert 0 <= x < 1000
    while b-a>1:
        m=(a+b)//2
        if F(m,den)**3 <= x:
            a=m
        else:
            b=m
    assert F(a,den)**3 <= x < F(b,den)**3
    return F(a,den)

def verify(rect,row):
    mode=int(row[0])
    b,c,e,*w=[F(int(v),10000) for v in row[1:]]
    assert 0 <= mode <= 6 and len(w)==4 and b>0
    assert all(0<=e<x<=1 for x in w)
    assert not e or mode==5
    rates=[b]*4
    slope=[b-2*x for x in w]
    const=-b*height-2*e*limit
    if mode<5:
        k=min(mode,3)
        assert c>0 and (c>=b if mode==3 else c<=b)
        rates[k]=c
        slope[k]=c-2*w[k]
        const+=(b-c)*(upper if mode==4 else cut)
    else:
        assert c==0
    const+=3*mu*sum(thirdroot(r*x*x) for r,x in zip(rates,w))
    v=[x-e if j<3 else x for j,x in enumerate(w)]
    for s in product(*rect):
        loss=sum(edge(s[i],s[j],v[i],v[j]) for i,j in pairs)
        score=const+sum(x*y for x,y in zip(s,slope))-loss
        assert score>=threshold,(rect,row,s,score)
    return mode

def walk(rect,depth=0):
    global single,multiple,maxdepth,splits
    maxdepth=max(depth,maxdepth)
    lo,hi=zip(*rect)
    rect=[(max(lo[:j+1]),min(hi[j:])) for j in indices]
    assert all(x<=y for x,y in rect)
    modes=[]
    while True:
        row=next(lines).split()
        if row[0]=='split':
            splits+=1
            j=int(row[1])
            assert j in indices
            a,b=rect[j]
            assert a<b
            mid=(a+b)/2
            for bounds in [(a,mid),(mid,b)]:
                child=rect.copy()
                child[j]=bounds
                walk(child,depth+1)
            return
        mode=verify(rect,row)
        modes.append(mode)
        if modes==[6]:
            single+=1
            return
        if modes==[5,4,3,2,1,0]:
            multiple+=1
            return
        assert len(modes)<6

if __name__=='__main__':
    splits=single=multiple=maxdepth=0
    lines=iter(Path(__file__).with_name("paired.txt").read_text().splitlines())
    walk([(F(0),F(1))]*4)
    assert not list(lines)
    assert splits+1==single+multiple
    print("Paired rational replay PASS.")
    print("Splits",splits,"Simple leaves",single,"Six-case leaves",multiple,"Depth",maxdepth)

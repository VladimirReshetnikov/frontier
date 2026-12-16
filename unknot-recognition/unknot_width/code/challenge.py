"""Reproducible generator of unknot diagrams using only braid identities."""
from random import Random
from width import *

def triples(i,s,t):
    # For a=i and b=i+1 either use aba=bab with all signs equal
    # or a b a^-1 = b^-1 a b and inverses, images by strand reflection.
    j=i+1
    if t: i,j=j,i
    return [(s*i,s*j,s*i),(s*i,s*j,-s*i),(s*i,-s*j,-s*i)]

def sample(rng,m,effort=160):
    w=[]
    flips={}
    for i in range(1,m-1):
        for s in (1,-1):
            for t in (0,1):
                for a,b,c in triples(i,s,t):
                    flips[(a,b,c)]=(abs(b)*(1 if c>0 else -1),abs(a)*(1 if b>0 else -1),abs(b)*(1 if a>0 else -1))
    # aba=bab, a b a^-1=b^-1 a b, a b^-1 a^-1=b^-1 a^-1 b
    for i in range(1,m):
        w.append(rng.choice([i,-i]))
        if i>=2:
            amt=rng.randrange(len(w))
            w=w[amt:]+w[:amt]
    for _ in range(effort):
        k=rng.randrange(len(w))
        w=w[k:]+w[:k]
        if rng.randrange(10)<2 and len(w)<24:
            g=rng.choice([1,-1])*rng.randrange(1,m)
            w[:0]=[g,-g]
        elif len(w)>1 and abs(abs(w[0])-abs(w[1]))>1:
            w[:2]=w[:2][::-1]
        elif len(w)>2 and tuple(w[:3]) in flips:
            w[:3]=flips[tuple(w[:3])]
    # Cyclic free reduction.
    while any(x==-y for x,y in zip(w,w[1:]+w[:1])):
        i=next(i for i,(x,y) in enumerate(zip(w,w[1:]+w[:1])) if x==-y)
        w=(w[i:]+w[:i])[2:]
    return w

if __name__=='__main__':
    rng=Random(9401)
    count=0
    for index in range(3000):
        m=rng.randrange(3,8)
        w=sample(rng,m)
        d=Diagram.from_braid(m,w)
        a=over_arcs(d)
        if fox(a)!=1:
            raise AssertionError(w)
        t=Table(a,2)
        if len(t.reps)>1:
            print(index,m,w,len(t.reps),flush=True)
            count+=1
            if count==10:break
    print('count',count)

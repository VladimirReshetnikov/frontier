"""Integer-only checks for exact p-adic closed-boundary counts."""
from math import comb
from collections import Counter
from itertools import combinations_with_replacement
from random import Random

def vp(a,p):
    v=0
    while a%p==0:
        a//=p
        v+=1
    return v

def weighted_pascal(E,p,scaled_depth=1):
    """Boundary by default. Scores are scaled by p-1; no floating point."""
    E=sorted(E)
    cols=list(range(E[-1]+1))
    A=[[comb(n,k) if k<=n else 0 for k in cols] for n in E]
    prev=1
    pivots=[]
    while A:
        _,_,i,k=min(((p-1)*vp(x,p)+scaled_depth*c,-c,i,j)
                    for i,row in enumerate(A) for j,(x,c) in enumerate(zip(row,cols)) if x)
        pivots.append(cols[k])
        row=A.pop(i)
        pivot=row[k]
        cols.pop(k)
        for i,a in enumerate(A):
            new=[]
            for j,x in enumerate(a):
                if j!=k:
                    y,r=divmod(pivot*x-a[k]*row[j],prev)
                    assert r==0
                    new.append(y)
            A[i]=new
        prev=pivot
    return set(pivots)


def spectrum(E,p):
    blocks={a:[] for a in range(p)}
    for n in E:
        q,a=divmod(n,p); blocks[a].append(q)
    m=max(map(len,blocks.values()))
    S={p*j+i for j in range(m) for i in range(sum(len(q)>j for q in blocks.values()))}
    Q={a:sum(q)%p for a,q in blocks.items() if len(q)==p}
    top=[a for a,q in blocks.items() if len(q)>=p]
    if p==3 and m==9:
        q=next(q for q in blocks.values() if len(q)==9)
        return set(range(0,24,3))|{27 if sum(q)%3 else 24}
    if len(top)==3:
        assert p>2 and all(len(blocks[a])==p for a in top)
        a,b,c=top
        slope=(Q[b]-Q[a])*pow(b-a,-1,p)%p
        if (Q[c]-Q[a]-slope*(c-a))%p:
            S.remove(p*(p-1)+2); S.add(p*p)
        elif slope:
            S.difference_update({p*(p-1)+1,p*(p-1)+2}); S.update({p*p,p*p+1})
    elif len(top)==2 and m==p:
        a,b=top
        if Q[a]!=Q[b]:
            S.remove(p*(p-1)+1); S.add(p*p)
    if p==2 and m==4:
        if any(len(q)==4 and sum(q)%2 for q in blocks.values()):
            S.remove(6); S.add(8)
    return S

def replay():
    rng=Random(291128)
    def check(E,p):
        assert weighted_pascal(E,p)==spectrum(E,p),(E,p,weighted_pascal(E,p),spectrum(E,p))
    n=0
    for t in range(2,8):
        from itertools import combinations
        for E in combinations(range(12),t):
            check(E,2); n+=1
    print(f'{n:,} binary supports exhausted inside [0,11].')
    n=0
    for p in (3,5,7,11,13,17):
        for t in (range(2,3*p+1) if p<=7 else (2,p,2*p,2*p+1,3*p)):
            for _ in range(3):
                E=rng.sample(range(6*p),t)
                check(E,p); n+=1
            for _ in range(1 if p<=7 else 0):
                E=[p*j for j in rng.sample(range(4*p),t)]
                check(E,p); n+=1
        for a in range(p):
            for b in range(a+1,p):
                for h in range(p):
                    E=[a+p*j for j in range(p)]+[b+p*j for j in range(p-1)]+[b+p*(p-1+h)]
                    if p<=7 or ((a,b) in ((0,1),(0,p-1),(p-2,p-1)) and h in (0,1)):
                        check(E,p); n+=1
        for s,u,v in ((0,0,0),(0,1,2),(0,0,1),(2,0,1)):
            E=[a+p*j for a in range(3) for j in range(p-1)]
            E += [a+p*(p-1+delta) for a,delta in enumerate((s,u,v))]
            check(E,p); n+=1
    for H in (range(9),list(range(8))+[9],list(range(8))+[10]):
        E=[1+3*j for j in H]
        check(E,3)
        assert max(spectrum(E,3))==(27 if sum(H)%3 else 24)
        n+=1
    print(f'{n:,} odd-prime spectra, including all three types of three-class correction.')
if __name__=='__main__':
    replay()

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
    return max(pivots)

def profile(E,p):
    n=Counter(e%p for e in E)
    m=max(n.values())
    return p*(m-1)+sum(x==m for x in n.values())-1

def canonical(rs,p):
    n=Counter(rs)
    return [a+p*j for a,m in n.items() for j in range(m)]

def sum_digits(x,p):
    v=0
    while x:
        x,r=divmod(x,p); v+=r
    return v

def main():
    rng=Random(2601128)
    hits=lifts=0
    for p in (2,3,5,7,11):
        for t in range(2,2*p):
            if p<=5:
                patterns=combinations_with_replacement(range(p),t)
            else:
                patterns=[sorted(rng.randrange(p) for _ in range(t)) for _ in range(15)]
                patterns += [[0]*t, [i%p for i in range(t)]]
            for m,rs in enumerate(patterns):
                E=canonical(rs,p)
                expected=profile(E,p)
                assert weighted_pascal(E,p)==expected,(p,E)
                hits+=1
                if m<5:
                    F=[e+p*rng.randrange(1,5) for e in E]
                    if len(set(F))<t:
                        continue
                    assert weighted_pascal(F,p)==expected,(p,F)
                    lifts+=1
    for p in (2,3,5,7,11,13):
        E=[p*j+a for j in range(p) for a in (0,1)]
        F=sorted(set(E)-{p*(p-1)}|{p*p})
        assert Counter(e%p for e in E)==Counter(e%p for e in F)
        assert weighted_pascal(E,p)==p*(p-1)+1
        assert weighted_pascal(F,p)==p*p
        # Direct unscaled witness: residue-zero block Z^p+pZ^{p-1};
        # residue-one block -pXZ^{p-1}.
        expr={p*j:(-1)**(p-j)*comb(p,j) +
                   (p*(-1)**(p-1-j)*comb(p-1,j) if j<p else 0) for j in range(p+1)}
        expr.update({p*j+1:-p*(-1)**(p-1-j)*comb(p-1,j) for j in range(p)})
        assert set(k for k,c in expr.items() if c)==set(F)
        vals=[(p-1)*vp(c,p)+k for k in range(p*p+1)
              if (c:=sum(a*comb(n,k) for n,a in expr.items() if n>=k))]
        assert min(vals)==p*p
    dilations=0
    for p in (2,3,5):
        for _ in range(24):
            E=sorted(rng.sample(range(15),rng.randrange(2,8)))
            for e in (1,2):
                assert weighted_pascal([3+p**e*j for j in E],p)==p*weighted_pascal(E,p,e*(p-1)+1)
                dilations+=1
    for p in (2,3,5):
        E=list(range(p*p-1))+[p*p]
        assert weighted_pascal([p*j for j in E],p)==p**3
    transport=0
    for p in (2,3,5):
        for t in (2*p,2*p+1,2*p+3):
            D=max(sum_digits(j,p) for j in range(t))
            modulus=p**((D-1)//(p-1)+1)
            for _ in range(8):
                E=rng.sample(range(2*t),t)
                F=[e+modulus*rng.randrange(1,4) for e in E]
                if len(set(F))!=t:
                    continue
                assert weighted_pascal(E,p)==weighted_pascal(F,p)
                transport+=1
    print(f'{hits:,} canonical profiles; {lifts} noncanonical lifts; 6 sharp exchanges; '
          f'{transport} general transport comparisons; {dilations} power-map comparisons; 3 over-boundary examples.')

if __name__=='__main__':
    main()

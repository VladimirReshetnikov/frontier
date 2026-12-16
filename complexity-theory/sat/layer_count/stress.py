"""Deterministic small experiments for layered and low-weight counting."""
from collections import Counter
from fractions import Fraction
from itertools import product, combinations
from math import comb
from random import Random
from circuit import words,simulate


def mixed():
    rng=Random(413)
    total=Counter()
    hist=Counter()
    for p,q in [(2,2),(2,4),(3,3),(5,5)]:
        for d in range(2,7):
            for rep in range(4):
                layers=[]
                for level in range(d):
                    gates=[]
                    for _ in range(1 if level==0 else 2):
                        def term():
                            return tuple(rng.choice([-2,-1,1,2]) for _ in range(rng.randrange(3)))
                        if rng.randrange(2):
                            # At most two raw clauses per layer.
                            gates.append(('c',[term()]))
                        else:
                            S={i for i in range(q) if rng.randrange(2)}
                            terms=[term() for _ in range(4)]
                            gates.append(('m',S,terms))
                    layers.append(gates)
                h,s=simulate(layers,2,p,q)
                total.update(s)
                hist[sum(h)]+=1
    print("Mixed circuits by satisfying inputs:",dict(sorted(hist.items())))
    print("Additional candidate counts:",total['candidate counts'])
    print("Additional pointwise comparisons:",total['pointwise final checks'])


def inversion(w,r,K):
    return sum((-1)**(j-r)*comb(j,r)*comb(w,j) for j in range(r,2*K+1))


def interval():
    # All 2^K inputs, with 12 Boolean outputs, including repeats.
    # For each interval the row construction is greedy. Its counts are
    # evaluated by direct sums over inputs using the two child identities.
    K=3
    X=words(K)
    signals=[[a,b,c,a^b,b^c,c^a,a&b,1-a,1-b,1-c,b,c] for a,b,c in X]
    n=len(signals[0])
    alpha=Fraction(5,4)
    beta=Fraction(30,29)
    cert={}
    score_count=0
    selected=0
    def exact(i,j,r,t):
        w=sum(signals[t][i:j])
        return cert[i,j][t]*inversion(w,r,K)
    for width in range(n+1):
        for i in range(n-width+1):
            j=i+width
            if width<=2*K:
                cert[i,j]=[1]*len(X)
                continue
            mid=(i+j)//2
            low=[]
            high=[]
            for t,z in enumerate(signals):
                a=sum(exact(i,mid,u,t)*exact(mid,j,v,t)
                      for u in range(K+1) for v in range(K+1-u))
                b=sum(exact(i,pos,K-1,t)*z[pos]*exact(pos+1,j,r,t)
                      for pos in range(i,j) for r in range(1,K+1))
                assert a==int(sum(z[i:j])<=K)
                assert 1-a-b==int(sum(z[i:j])>2*K)
                low.append(a)
                high.append(1-a-b)
            # l=1 here. All attainable parity rows are subsets of size <=2.
            choices=set(tuple(sum(z[pos] for pos in r)%2 for z in signals)
                        for k in range(3) for r in combinations(range(i,j),k))
            cur=[Fraction(1)]*len(X)
            def score(vals):
                return sum(l*v+h/v for v,l,h in zip(vals,low,high))
            for _ in range(320*(K+1)):
                if score(cur)<1: break
                candidates=[[v*alpha**s/beta for v,s in zip(cur,row)]
                            for row in sorted(choices)]
                best=min(candidates,key=score)
                score_count+=len(candidates)
                assert score(best)<=Fraction(319,320)*score(cur)
                cur=best
                selected+=1
            assert score(cur)<1
            cert[i,j]=[int(v<=1) for v in cur]
            for r in range(K+1):
                for t,z in enumerate(signals):
                    assert exact(i,j,r,t)==int(sum(z[i:j])==r)
    print("Interval certificates, row scores, selected rows:",len(cert),score_count,selected)
    print("Output weights in full example:",[sum(w) for w in signals])


if __name__=="__main__":
    if not __debug__: raise SystemExit("Assertions must be enabled")
    mixed()
    interval()


"""Check the terminal weights and lift reciprocal quadratic prefixes."""
from collections import Counter
from digit_core import W, scan, easy, mul, solve
from math import comb
from itertools import product

def elementary(count,D,M):
    F=[1]+[0]*D
    for a,n in count.items():
        if not a or not n: continue
        T=[1,-a]+[0]*(D-1)
        while n:
            if n&1: F=mul(F,T,D,M)
            n//=2
            if n: T=mul(T,T,D,M)
    return F

def lifted_quadratic(p,trace,norm,L):
    D=p+1
    B=p**(p+2)
    sigma=[2,trace]
    for j in range(2,p):
        sigma.append((trace*sigma[-1]-norm*sigma[-2])%p)
    A=[[pow(a,j,p) for a in range(1,p)] for j in range(1,p)]
    mult=solve(A,sigma[1:],p)
    count=Counter({a:n or p for a,n in enumerate(mult,1)})
    F=elementary(count,D,p)
    count[1]+=p*F[p]
    count[0]=B+2-sum(count.values())
    assert count[0]>=0
    assert sum(count.values())==B+2
    z=list(range(1,p-1))
    A=[[-pow(a,j-3,p)*(a*a-trace*a+norm) for a in z] for j in range(3,p+1)]
    ph=p
    for _ in range(1,L):
        F=elementary(count,D,ph*p)
        assert all(x%ph==0 for x in F[3:p+1])
        dx=solve(A,[-x//ph for x in F[3:p+1]],p)
        for j,x in enumerate(dx):
            count[z[j]]-=1
            z[j]+=ph*x
            count[z[j]]+=1
        ph*=p
    F=elementary(count,D,ph)
    assert F[1]%p==-trace%p and F[2]%p==norm%p
    assert F[3:p+1]==[0]*(p-2) and F[p+1]%p==(4*norm-trace*trace)%p!=0
    # Check the actual shifted moment generating function f_{<=2}/f mod p^L.
    R=[1]
    for j in range(1,p+2):
        R.append(((F[j] if j<=2 else 0)-sum(F[d]*R[j-d] for d in range(1,j+1)))%ph)
    assert R[1:p+1]==[0]*p and R[p+1]%p
    return count

def replay():
    strict=[(4,4),(8,8),(12,12),(15,16),(16,17),(17,17),(20,20),(24,24),(28,28),(30,32),(31,32)]
    assert [(t,scan(2,t)[1]) for t in range(2,32) if scan(2,t)[1]>t-1]==strict
    for t,K in strict:
        i,J=scan(2,t)
        assert K==J and (K-i<=2 or easy(2,i,K))
    pairs=0
    for p in (2,3,5,7,11,13,17,19,23,29,31,53,101,257):
        B=32 if p==2 else p**(p+2)
        if p>2:
            for t in (range(B-p,B) if p<100 else (B-p,B-p+1,B-2,B-1)):
                i,K=scan(p,t)
                assert i==t-1 and K==(B if t==B-p else t+p-1)
                assert K-i<=p or easy(p,i,K)
                pairs+=1
        for t in (range(B,B+p+1) if p<100 else (B,B+1,B+2,B+p-1,B+p)):
            i,K=scan(p,t)
            assert (i,K)==(B-1,B+p),(p,t,i,K)
            assert 0<=W(i,p)-W(K,p)<p-1
            assert all(W(k,p)<W(K,p) for k in range(i+1,K))
            assert max(W(k,p) for k in range(max(0,i-p-6),i))<W(K,p)
            assert W(K-1,p)<W(K,p)
            pairs+=1
        assert scan(p,B+p+1)[1]==B+p
        pairs+=1
    lifts=0
    for p in (3,5,7,11,13,17,19):
        for trace in (range(p) if p<=7 else (0,1,2)):
            for norm in range(1,p):
                delta=(trace*trace-4*norm)%p
                if pow(delta,(p-1)//2,p)!=p-1: continue
                for L in (1,2,4,7):
                    lifted_quadratic(p,trace,norm,L)
                    lifts+=1
    f=elementary({1:3,0:31},3,2)
    assert f==[1,1,1,1]
    p=11; B=p**(p+2); K=scan(p,B)[1]
    assert p*(K-1)==379749833583351
    print(f'{pairs:,} terminal scans, all 30 binary budgets below 32, and {lifts} exact quadratic lifts.')
    print(f'p=11: first failure at {B:,} terms; deep={K-1:,}; first boundary={p*(K-1):,}.')
if __name__=='__main__': replay()

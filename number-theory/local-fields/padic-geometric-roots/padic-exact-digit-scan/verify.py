"""Exact digit cutoff and compressed exponent witnesses; stdlib only."""
from collections import Counter
from math import comb

def digits(n,p):
    H=S=0
    while n:
        n,d=divmod(n,p); H+=1; S+=d
    return H,S

def W(n,p):
    return (p-1)*n+digits(n,p)[1]

def scan(p,t):
    H=digits(t-1,p)[0]
    i=max(range(max(0,t-H),t),key=lambda j:(W(j,p),j))
    K=max([t-1]+[k for k in range(t,t+H-1) if W(k,p)<=W(i,p)])
    return i,K

def easy(p,i,K):
    return all(W(k,p)>=W(K,p) for k in range(i+1,K))

def mul(A,B,D,M):
    C=[0]*(D+1)
    for j,a in enumerate(A):
        if a:
            for k in range(D+1-j):
                C[j+k]+=a*B[k]
    return [a%M for a in C]

def homogeneous(count,D,M):
    H=[1]+[0]*D
    for a,n in count.items():
        if not a or not n: continue
        T=[pow(a,j,M) for j in range(D+1)]
        while n:
            if n&1: H=mul(H,T,D,M)
            n//=2
            if n: T=mul(T,T,D,M)
    return H

def solve(A,b,p):
    A=[[z%p for z in r]+[v%p] for r,v in zip(A,b)]
    n=len(A)
    for k in range(n):
        j=next(j for j in range(k,n) if A[j][k])
        A[j],A[k]=A[k],A[j]
        d=pow(A[k][k],-1,p)
        A[k]=[z*d%p for z in A[k]]
        for j,r in enumerate(A):
            if j==k: continue
            f=r[k]
            A[j]=[(v-f*w)%p for v,w in zip(r,A[k])]
    return [r[-1] for r in A]

def witness(p,s,D,L):
    if D<p:
        count=Counter({a:(-1)**(D-a)*comb(D,a)%p for a in range(1,D+1)})
    elif p==2:
        count=Counter({1:2})
    else:
        count=Counter({a:p for a in range(1,p)})
        count[1]+=p
    count[0]=s-sum(count.values())
    assert count[0]>=0
    z=list(range(1,D))
    A=[[pow(a,j,p) for a in z] for j in range(D-1)]
    H=homogeneous(count,D,p)
    assert H[1:D]==[0]*(D-1) and H[D]%p
    ph=p
    for _ in range(1,L):
        H=homogeneous(count,D,ph*p)
        assert all(not (x%ph) for x in H[1:D])
        dx=solve(A,[-x//ph for x in H[1:D]],p)
        for j,x in enumerate(dx):
            count[z[j]]-=1
            z[j]+=ph*x
            count[z[j]]+=1
        ph*=p
    H=homogeneous(count,D,ph)
    assert sum(count.values())==s and all(v>=0 for v in count.values())
    assert H[1:D]==[0]*(D-1) and H[D]%p
    return +count

def replay():
    pairs=lifts=0
    for p in (2,3,5,7,11,17,23,31,71):
        B=p**(p+2)
        ts={t for m in range(1,p+3) for t in range(max(2,p**m-2*p-5),min(B-p+1,p**m+2*p+5)+1)}
        if p==2:ts.update(range(2,32))
        for t in sorted(ts):
            i,K=scan(p,t)
            H=digits(t-1,p)[0]
            j=max(range(max(0,t-4*H),t),key=lambda x:(W(x,p),x))
            J=max([t-1]+[x for x in range(t,t+4*H) if W(x,p)<=W(j,p)])
            assert (i,K)==(j,J)
            assert K==t-1 or K-i<=p or easy(p,i,K),(p,t,i,K)
            pairs+=1
    for p in (2,3,5,7,11,17,23):
        for D in range(1,p+1):
            for s in (p*p,p*p+1,p**(p+1)+1):
                for L in (1,2,4,6):
                    witness(p,s,D,L); lifts+=1
    p=11
    t=p**11
    i,K=scan(p,t)
    assert K==285311670620 and p*K==3138428376820
    witness(p,i+1,K-i,12)
    print(f'{pairs:,} digit scans with independent wider scans; {lifts+1} compressed witnesses.')
    print(f'p=11, t={t:,}: i={i:,}, deep={K:,}, boundary={p*K:,}.')
    print(f'Uniform p=11 budget: {p**(p+2)-p+1:,}.')

if __name__=='__main__': replay()

from math import prod, gcd
from fractions import Fraction as F

def v(n,p):
    n=F(n)
    assert n
    a,b=n.numerator,n.denominator
    e=0
    while a%p==0: a//=p;e+=1
    while b%p==0: b//=p;e-=1
    return e

def mod(x,M):
    x=F(x)
    return x.numerator*pow(x.denominator,-1,M)%M

def ff(x,j):
    return prod(range(x-j+1,x+1))

def solve(A,B,M):
    A=[list(row)+[b] for row,b in zip(A,B)]
    for i in range(len(A)):
        k=next(j for j in range(i,len(A)) if gcd(A[j][i],M)==1)
        A[i],A[k]=A[k],A[i]
        u=pow(A[i][i],-1,M)
        A[i]=[u*x%M for x in A[i]]
        for j in range(len(A)):
            if j!=i:
                c=A[j][i]
                A[j]=[(a-c*b)%M for a,b in zip(A[j],A[i])]
    return [row[-1] for row in A]

def certificate():
    p=17; M=p**5; N=p**3+2; U=5
    us=[258,7,27]; counts=[2,2,7,13,8]
    assert sum(counts)==32
    b=[F((-p)**j,ff(N,j)) for j in range(1,max(us)+1)]
    mat=[[ff(u,j) for j in (1,2,3)] for u in us]
    # Exact inverse via small rational elimination.
    rows=[[F(x) for x in row]+[F(i==j) for j in range(3)] for i,row in enumerate(mat)]
    for i in range(3):
        k=next(j for j in range(i,3) if rows[j][i])
        rows[i],rows[k]=rows[k],rows[i]
        q=rows[i][i]; rows[i]=[x/q for x in rows[i]]
        for j in range(3):
            if i!=j:
                q=rows[j][i];rows[j]=[x-q*y for x,y in zip(rows[j],rows[i])]
    inv=[row[3:] for row in rows]
    target=[mod(-sum(row)/b[j],M) for j,row in enumerate(inv)]
    A=[]
    for j,row in enumerate(inv):
        A.append([0 if k<=U else mod(b[k-1]/b[j]*sum(c*ff(u,k) for c,u in zip(row,us)),M)
                  for k in range(1,max(us)+1)])
        A[-1][j]=1
    for j in (3,4):
        A.append([int(j==k) for k in range(max(us))]);target.append(0)
    roots=[p*j for j in range(N-sum(counts))]
    roots += [a+p*j for a,c in enumerate(counts,1) for j in range(c-1)]
    assert len(roots)==N-U==len(set(roots))
    G=[1]+[0]*max(us)
    for r in roots:
        for j in range(max(us),0,-1):
            G[j]=(G[j]-r*G[j-1])%M
    B=[[(sum(row[k-1]*G[k-j] for k in range(j,max(us)+1)))%M
        for j in range(1,U+1)] for row in A]
    rhs=[(t-sum(row[k-1]*G[k] for k in range(1,max(us)+1)))%M for t,row in zip(target,A)]
    out=solve(B,rhs,M)
    for row,r in zip(B,rhs): assert sum(a*b for a,b in zip(row,out))%M==r
    def q(y):
        x=1
        for c in out: x=(x*y+c)%M
        return x
    assert [r for r in range(p) if q(r)%p==0]==list(range(1,6))
    assert all(q(r)!=0 for r in roots)
    assert sum(q(r)%p==0 for r in roots)==27
    val=[v(q(r),p) for r in roots if q(r)%p==0]
    assert max(val)==1
    return out,max(val)

def cap_checks():
    total=0
    for p in (5,7,11,13,17,19,23):
        B=p**4
        for d,stop in [(1,B-4),(2,B-2),(3,B-1),(4,B-1)]:
            w=[0]
            for k in range(1,B+1):
                a=k; s=d
                while a%p==0: s-=1;a//=p
                w.append(w[-1]+s)
            W=K=0
            suffix=w.copy()
            for k in range(B-1,-1,-1):suffix[k]=min(w[k],suffix[k+1])
            for t in range(2,stop+1):
                W=max(W,w[t-1])
                while K<B and suffix[K+1]<=W: K+=1
                x=t-1
                if d==1:
                    if t%p==0 or t%p**2==1: x=t
                    if t%p**2 in (0,p**2-1): x=t+1
                    n=(t+2)//p**3*p**3
                    if 0<n<B and abs(n-t)<=2: x=n+min(t-n+2,2)
                elif d in (2,3) and t%p**d==0: x=t
                assert K==x,(p,d,t,K,x)
                total+=1
    return total

if __name__=='__main__':
    print('p=17: monic degree-5 tail modulo 17^5 and max collision valuation:',certificate())
    print('Exact scalar caps checked:',cap_checks())

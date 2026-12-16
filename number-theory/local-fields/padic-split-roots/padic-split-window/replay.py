from math import prod, comb, factorial, gcd

def mul(f,g,M):
    out=[0]*(len(f)+len(g)-1)
    for i,a in enumerate(f):
        for j,b in enumerate(g):
            out[i+j]=(out[i+j]+a*b)%M
    return out

def split(n,p):
    a=0
    while n%p==0: n//=p;a+=1
    return a,n

def solve(A,B,M):
    rows=[list(x)+[y] for x,y in zip(A,B)]
    for i in range(len(rows)):
        k=next(j for j in range(i,len(rows)) if gcd(rows[j][i],M)==1)
        rows[i],rows[k]=rows[k],rows[i]
        inv=pow(rows[i][i],-1,M)
        rows[i]=[x*inv%M for x in rows[i]]
        for j in range(len(rows)):
            if i!=j:
                fac=rows[j][i]
                rows[j]=[(x-fac*y)%M for x,y in zip(rows[j],rows[i])]
    return [r[-1] for r in rows]

def baseline(p,N,d,us,U,M):
    h=len(us); K=max(us)
    # b_j = p**v_j * unit_j. Store units to a precision allowing division.
    L=5+h*d
    MM=M*p**L
    b=[(0,1)]
    for j in range(1,K+1):
        a,c=split(N-j+1,p)
        v,u=b[-1]
        b.append((v+d-a,-u*pow(c,-1,MM)%MM))
    def H(x):
        return prod((1-x*pow(u,-1,MM))%MM for u in us)%MM
    target=[]
    for j in range(1,h+1):
        e=sum((-1)**(j-k)*comb(j,k)*H(k) for k in range(j+1))*pow(factorial(j),-1,MM)%MM
        a,c=b[j]
        if a>0:
            assert e%p**a==0
            e//=p**a
        else: e*=p**(-a)
        target.append((e*pow(c,-1,M))%M)
    P=[1]
    for u in us: P=mul(P,[-u,1],M)
    basis=[]
    f=[1]
    for j in range(h):
        basis.append(f)
        f=mul(f,[-j-1,1],M)
    R=[1]+[0]*(h-1)
    A=[[int(j==k) for k in range(K)] for j in range(U)]
    for k in range(1,K+1):
        if k>U:
            q=R.copy()
            for j in range(h-1,-1,-1):
                c=q[j]%M
                for i,z in enumerate(basis[j]): q[i]=(q[i]-c*z)%M
                a=b[k][0]-b[j+1][0]
                assert a>0
                A[j][k-1]=(c*p**a*b[k][1]*pow(b[j+1][1],-1,M))%M if a<split(M,p)[0] else 0
        R=mul(R,[-k,1],M)
        c=R.pop()
        R=[(a-c*b)%M for a,b in zip(R,P)]
    return A,target+[0]*(U-h)

def example():
    p=11; M=p**3; N=14644; U=7
    us=(350,984,669,665); m=(7,2,10,9,11,3,10)
    lifts=list(range(11,11*14593,11))
    lifts += [a+11*j for a,c in enumerate(m,1) for j in range(1,c)]
    lifts[lifts.index(49)]=170
    assert len(lifts)==len(set(lifts))==N-U
    A,T=baseline(p,N,1,us,U,M)
    K=max(us)
    G=[1]+[0]*K
    for y in lifts:
        y%=M
        for k in range(K,0,-1): G[k]=(G[k]-y*G[k-1])%M
    B=[[sum(row[k-1]*G[k-j] for k in range(j,K+1))%M
        for j in range(1,U+1)] for row in A]
    rhs=[(c-sum(row[k-1]*G[k] for k in range(1,K+1)))%M for c,row in zip(T,A)]
    Q=solve(B,rhs,M)
    assert Q==[753,575,1197,752,442,1232,141],Q
    def evaluate(y):
        a=1
        for c in Q: a=(a*y+c)%M
        return a
    rr=[r for r in range(M) if evaluate(r)==0]
    assert sorted(rr)==sorted([265,662,1268,774,1259,1293,381])
    assert sorted(r%p for r in rr)==list(range(1,8))
    assert not set(rr)&{y%M for y in lifts}
    print('11-adic witness: degree-seven factor mod 1331:', Q, flush=True)
    print('Distinct Hensel roots mod 1331:',rr,flush=True)

def cap_checks():
    count=0
    for p in (11,13,17,19):
        P=p**5
        for d in (1,2,3,4,5):
            w=[0]
            for k in range(1,P+1): w.append(w[-1]+d-split(k,p)[0])
            # Last qualifying index for each possible weight via suffix minima.
            m=w.copy()
            for k in range(P-1,-1,-1): m[k]=min(m[k],m[k+1])
            W=K=0
            step=p**d
            for t in range(2,P-4):
                W=max(W,w[t-1])
                while K<P and m[K+1]<=W: K+=1
                n=((t+step//2)//step)*step
                h=split(n,p)[0]//d if 0<n<P else 0
                expected=min(t+h-1,n+h-1) if abs(t-n)<h else t-1
                assert K==expected,(p,d,t,K,expected)
                count+=1
    print('Exact scalar caps checked:',count)

def conic_checks():
    cases=0
    for p in range(11,258,2):
        if any(p%d==0 for d in range(2,int(p**.5)+1)): continue
        for h in (3,4):
            valid=0
            for x in range(p):
                for y in range(p):
                    if h==3:
                        if (x*x+x*y+y*y-1)%p: continue
                        nodes=[1+x,1+y,1-x-y]
                    else:
                        if (x*x+y*y-10)%p: continue
                        half=pow(2,-1,p)
                        nodes=[(3+x)*half,(3-x)*half,(3+y)*half,(3-y)*half]
                    if any(not (u%p) for u in nodes): continue
                    f,g=[1],[1]
                    for k,u in enumerate(nodes):
                        f=mul(f,[-u,1],p)
                        g=mul(g,[-k,1],p)
                    assert f[1:]==g[1:] and f[0]!=g[0]
                    valid+=1
                    cases+=1
            assert valid
    print('Nonzero unit conic points checked:', cases)

if __name__=='__main__':
    example()
    conic_checks()
    cap_checks()

def W(n,p):
    w=(p-1)*n
    while n:
        n,d=divmod(n,p)
        w+=d
    return w

def scan(p,t):
    H=0; q=t-1
    while q:
        q//=p; H+=1
    i=max(range(max(0,t-H),t),key=lambda j:(W(j,p),j))
    M=W(i,p)
    K=max([t-1]+[k for k in range(t,t+H-1) if W(k,p)<=M])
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

def solve(A,b,p):
    A=[[z%p for z in r]+[v%p] for r,v in zip(A,b)]
    n=len(A)
    for k in range(n):
        j=next(j for j in range(k,n) if A[j][k])
        A[j],A[k]=A[k],A[j]
        d=pow(A[k][k],-1,p)
        A[k]=[z*d%p for z in A[k]]
        for j,r in enumerate(A):
            if j!=k:
                f=r[k]
                A[j]=[(v-f*w)%p for v,w in zip(r,A[k])]
    return [r[-1] for r in A]

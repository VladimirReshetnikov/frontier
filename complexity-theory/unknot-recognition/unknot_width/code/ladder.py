"""Small dense ladder experiment on a cyclic overarc list."""
def ladder(a,turns=1):
    n=len(a)
    m=n*turns+1
    N=2*m
    p=list(range(N*N))
    def f(x):
        while p[x]!=x:
            p[x]=p[p[x]]
            x=p[x]
        return x
    def merge(i,j):
        x,y=f(i),f(j)
        if x==y:return False
        p[max(x,y)]=min(x,y)
        return True
    letters=[i*N+i+m for i in range(n)]
    for i in range(N):
        merge(i*N+i,0)
    for i in range(m):
        merge(i*N+i+m,letters[i%n])
        merge((i+m)*N+i,letters[i%n])
    for i in range(m-1):
        for r in (i,i+m):
            merge(r*N+r+1,letters[a[i%n]])
            merge((r+1)*N+r,letters[a[i%n]])
    rounds=0
    while True:
        rounds+=1
        ch=False
        for z in range(N*N):
            j=f(z)
            ch|=merge((z%N)*N+z//N,(j%N)*N+j//N)
        mul={}
        for i in range(N):
            for j in range(N):
                x=f(i*N+j)
                for k in range(N):
                    key=x,f(j*N+k)
                    ch|=merge(i*N+k,mul.setdefault(key,i*N+k))
        l=len(set(map(f,letters)))
        if not ch or l==1:
            return l,rounds

"""Exact power checks. No external packages. Run with assertions enabled."""
from collections import Counter, defaultdict
from math import comb
from functools import cache


@cache
def size(x):
    return 1+sum(map(size,x))


def attach(x,y):
    # Retain the weak suffix records when the final child y is attached.
    i = len(x)
    while i and x[i-1] < y:
        i-=1
    return x[:i]+(y,)


def direct(n):
    # Counts all binary bracketings via the unique outer split.
    f=[Counter(),Counter({():1})]
    for i in range(2,n+1):
        c=Counter()
        for k in range(1,i):
            for x,a in f[k].items():
                for y,b in f[i-k].items():
                    c[attach(x,y)]+=a*b
        assert c.total()==comb(2*i-2,i-1)//i
        f.append(c)
    return f


@cache
def stats(t):
    vals=[stats(y) for y in t]
    return (int(bool(t))+sum(a for a,b in vals),
            int(t>((),))+sum(b for a,b in vals))


def mod2(n):
    # Forest series = exp(sum_{k>=1} T(x^k;u^k,v^k)/k).
    # Differentiate in x and work in Z[C4 x C2].
    f=[{(0,0):1}]
    z=[{}]
    h=[defaultdict(int) for _ in range(n+1)]
    for i in range(1,n+1):
        t=defaultdict(int)
        for (a,b),w in f[i-1].items():
            t[((a+int(i>1))%4,(b+int(i>2))%2)]+=w
        z.append(t)
        for k in range(1,n//i+1):
            for (a,b),w in t.items():
                h[k*i][k*a%4,k*b%2]+=i*w
        y=defaultdict(int)
        for k in range(1,i+1):
            for (a,b),w in h[k].items():
                for (c,d),u in f[i-k].items():
                    y[(a+c)%4,(b+d)%2]+=w*u
        assert all(w%i==0 for w in y.values())
        f.append({a:w//i for a,w in y.items()})
    return z


def run():
    assert __debug__
    N=15
    f=direct(N)
    levels=[[]]+[[x for x,v in f[j].items() if size(x)==j] for j in range(1,N+1)]
    q=mod2(400)
    print('length, minimal answers, all answers')
    for j in range(1,N+1):
        assert Counter((a%4,b%2) for a,b in map(stats,levels[j]))==q[j]
        assert len(f[j])==1-j+sum(map(len,levels[:j+1]))
        for x in levels[j]:
            assert f[j][x]==1
            if j+2<=N and j>=3:
                a,b=stats(x)
                assert f[j+1][x]==a-1
                assert f[j+2][x]==a*(a-1)//2+b-1
        mult=Counter(f[j].values())
        if j>=4:
            assert mult[1]==len(levels[j])+2*j-7
        if j>=5:
            assert mult[2]==comb(j-3,2)+(j-4)**2//4+j-5
        print(j,len(levels[j]),len(f[j]))
    pairs=0
    for j in range(1,(N-2)//2+1):
        for x in levels[j]:
            a,b=(x,()),(x+((),),)
            # Test at the root and inside two different larger contexts.
            for l,r in [(a,b),((a,),(b,)),(tuple(sorted((a,((),)),reverse=True)),
                                         tuple(sorted((b,((),)),reverse=True)))]:
                m=size(l)
                if m+j>N:
                    continue
                assert m==size(r)
                assert [f[m+t][r]-f[m+t][l] for t in range(j+1)]==[0]*j+[1]
                pairs+=1
    print('switch tests',pairs)
    print('n, total variation for (c1,c2) mod 2, sign of c1 bias')
    for n in (5,10,20,30,50,75,100,150,200,300,400):
        c=Counter()
        for (a,b),v in q[n].items():
            c[(a-1)%2,(a*(a-1)//2+b-1)%2]+=v
        w=c.total()
        v=sum(abs(4*c[i,j]-w) for i in range(2) for j in range(2))
        bias=c[0,0]+c[0,1]-c[1,0]-c[1,1]
        print(n,'%.9g'%(v/(8*w)),(bias>0)-(bias<0))
    print('binary inputs covered',sum(t.total() for t in f))
    print('All checks passed.')


if __name__=='__main__':
    run()

"""Tiny tests of Section 10. No fast tensor algorithm is used.
For speed we retain all test buckets and evaluation points at once.
The proof streams them, recomputing when necessary.
"""
from collections import Counter
from itertools import permutations
from math import factorial, isqrt, prod
from transfer import minor, powers, subsets

def root_setup(N, bound):
    """Choose a prime and lift a primitive Nth root by Newton correction."""
    p=N+1
    while any(p%i==0 for i in range(2,isqrt(p)+1)):
        p+=N
    w=next(x for x in range(2,p) if pow(x,N,p)==1
           and all(pow(x,j,p)!=1 for j in range(1,N) if N%j==0))
    q=p
    while q<=2*bound:
        delta=((pow(w,N,p*q)-1)//q)%p
        w+=(-delta*pow(N*pow(w,N-1,p),-1,p)%p)*q
        q*=p
    assert pow(w,N,q)==1 and all((pow(w,j,p)-1)%p for j in range(1,N))
    return w,q

def hc(A):
    """Numerical tour polynomial by signed principal minors, fixing vertex 0."""
    n=len(A)
    ans=0
    for S in subsets(range(1,n)):
        a=[int(i not in S) for i in range(n)]
        ans+=(-1)**len(S)*minor(A,S,S)*powers(A,a,a)
    return ans

def moments(cost,m):
    n=len(cost)
    b=2*n+1
    N=m*b
    B=n*max([1]+[abs(c) for row in cost for c in row if c is not None])
    w,q=root_setup(N,2**n*factorial(n)*B**2)
    def weight(t,c):
        if c is None:
            return 0
        return pow(t,b*(c%m),q)*(2+2*c*t+(c*t)**2)%q
    values=[]
    for a in range(N):
        t=pow(w,a,q)
        values.append(hc([[weight(t,c) for c in row] for row in cost])%q)
    def coeff(j,scale):
        s=sum(pow(w,-a*j,q)*val for a,val in enumerate(values))*pow(N,-1,q)%q
        if s>q//2:
            s-=q
        assert s%scale==0
        return s//scale
    return [(coeff(b*r,2**n),coeff(b*r+1,2**n),coeff(b*r+2,2**(n-1)))
            for r in range(m)]

def brute(cost):
    cnt=Counter()
    n=len(cost)
    for tail in permutations(range(1,n)):
        arcs=[cost[i][j] for i,j in zip((0,)+tail,tail+(0,))]
        if None not in arcs:
            cnt[sum(arcs)]+=1
    return cnt

def cycle_cost(steps):
    n=len(steps)
    return [[steps[(j-i)%n] for j in range(n)] for i in range(n)]

def check(cost):
    exact=brute(cost)
    for m in range(1,151):
        parts=moments(cost,m)
        for r,trip in enumerate(parts):
            assert trip==tuple(sum(v*t**j for t,v in exact.items() if t%m==r)
                               for j in range(3))
        if any(A*E!=B*B for A,B,E in parts):
            assert len(set(t%m for t in exact))<len(exact)
            continue
        recovered={B//A:A for A,B,E in parts if A}
        assert recovered==exact
        return m,len(recovered),sum(recovered.values())
    raise AssertionError("Test exceeded small-modulus range")

def ranks(u,v):
    """Compare all three statistics by packing S,F into base n!+1."""
    n=len(u)
    base=factorial(n)+1
    step=2*n*n+1
    target=Counter()
    for w in permutations(v):
        diff=[abs(a-b) for a,b in zip(u,w)]
        target[sum(x*x for x in diff),sum(diff),max(diff)]+=1
    one=(1,)*n
    previous=0
    decoded=Counter()
    for cap in range(2*n+1):
        T=[base**(d*d*step+d) if d<=cap else 0 for d in range(2*n+1)]
        A=[[T[abs(a-b)] for b in v] for a in u]
        current=powers(A,one,one)
        diff=current-previous
        assert diff>=0
        previous=current
        k=0
        while diff:
            diff,z=divmod(diff,base)
            if z: decoded[k//step,k%step,cap]=z
            k+=1
    assert decoded==target
    dist=Counter()
    for (s,f,cap),count in decoded.items():
        dist[s]+=count
    assert sum(dist.values())==factorial(n)
    return dict(sorted(dist.items()))

if __name__=="__main__":
    if not __debug__: raise SystemExit("Assertions must be enabled")
    a=cycle_cost([None,1,2,-2])
    assert moments(a,2)[0]==(2,-4,80)
    assert brute(a)=={-8:1,3:4,4:1}
    cases=[a,cycle_cost([None,1,None,1]),cycle_cost([None,None,1,None]),
           cycle_cost([None,2**92,-3,-2**81]),cycle_cost([None,1,1,1,1])]
    b=[row[:] for row in a]
    b[3][1]=None
    b[2][3]=-7
    cases.append(b)
    results=[check(c) for c in cases]
    assert results[0]==(5,3,6)
    print("Tour spectra (first separating modulus, distinct costs, tours):",results)
    print("Spearman, doubled untied ranks, n=4:",ranks((2,4,6,8),(2,4,6,8)))
    tied=ranks((3,3,6,8),(2,5,5,8))
    assert tied=={6:4,18:4,24:2,36:4,48:2,54:4,66:4}
    print("Spearman, doubled midranks, n=4:",tied)

"""Exact compressed deep-disk root maxima; Python 3 standard library."""
from fractions import Fraction as Q
from math import comb
from collections import deque
from random import Random

def vp(n,p):
    assert n
    v=0
    while n%p==0: n//=p; v+=1
    return v

def digits(n,p):
    s=h=0
    while n:
        n,a=divmod(n,p); s+=a; h+=1
    return s,h

def params(p,t,r):
    # Weights are stored with a common denominator.
    gap=Q(r)-Q(1,p-1)
    assert gap>0 and t>=2
    b=gap.denominator*(p-1)
    d=int(gap*b)
    def w(j): return d*j+gap.denominator*digits(j,p)[0]
    n=t-1
    H=digits(n,p)[1]
    W=max(w(j) for j in range(max(0,n-b*H//d),t))
    K=max(j for j in range(n,W//d+1) if w(j)<=W)
    if K==n: return None
    mu=min(map(w,range(t,K+1)))
    L=1+(W-mu)//b
    J=max(0,(mu-b*(L+H))//d+1)
    assert 1<=L<=H and J<t
    return b,w,W,K,L,J

def add_factor(f,a,m):
    return (1,)+tuple((c-a*b)%m for c,b in zip(f[1:],f))

def solve(rows,p,L):
    """Test consistency mod p**L: clear a pivot column, then eliminate its variable."""
    m=p**L
    rows=[list(row) for row in rows]
    for i in range(len(rows)):
        cand=[(vp(x,p),j,k) for j in range(i,len(rows))
              for k,x in enumerate(rows[j][:-1]) if x]
        if not cand:
            return all(row[-1]==0 for row in rows[i:])
        v,j,k=min(cand)
        rows[i],rows[j]=rows[j],rows[i]
        row=rows[i]
        if row[-1]%p**v: return False
        inv=pow(row[k]//p**v,-1,m)
        for j in range(i+1,len(rows)):
            fac=(rows[j][k]//p**v)*inv % m
            rows[j]=[(a-fac*b)%m for a,b in zip(rows[j],row)]
    return True

def high_test(p,t,P,f,lower=None):
    b,w,W,K,L,J=P
    n=t-J
    m=p**L
    forms=[[int(i==j) for i in range(n)] for j in range(n)]
    for j in range(t,K+1):
        forms.append([ -sum(f[d]*forms[j-J-d][i] for d in range(1,j-J+1))%m
                       for i in range(n)])
    for k in range(K,max(t-1,lower or 0),-1):
        for u in range(1+(W-w(k))//b):
            alpha=w(k)+u*b
            out=[]
            for j,a in enumerate(forms,J):
                diff=alpha-w(j)
                if j==k: ell,rhs=u+1,p**u
                elif j<k: ell,rhs=-(-diff//b),0
                else: ell,rhs=1+diff//b,0
                if ell>0:
                    s=p**(L-min(L,ell))
                    out.append([(x*s)%m for x in a]+[(rhs*s)%m])
            if solve(out,p,L): return k
    return t-1 if lower is None else lower

def fixed(E,p,r):
    t=len(E)
    P=params(p,t,r)
    if P is None: return t-1
    *_,K,L,J=P
    f=(1,)+(0,)*(K-J)
    for a in E: f=add_factor(f,a,p**L)
    return high_test(p,t,P,f)

def multiply(f,g,m):
    return tuple(sum(f[j]*g[i-j] for j in range(i+1))%m
                 for i in range(len(f)))

def fixed_counts(counts,p,r):
    """Input: map from exponent representatives to positive multiplicities."""
    t=sum(counts.values())
    P=params(p,t,r)
    if P is None: return t-1
    *_,K,L,J=P
    m,D=p**L,K-J
    f=(1,)+(0,)*D
    for a,n in counts.items():
        g=(1,-a%m)+(0,)*(D-1)
        while n:
            if n&1: f=multiply(f,g,m)
            n//=2
            if n: g=multiply(g,g,m)
    return high_test(p,t,P,f)

def global_max(p,t,r):
    P=params(p,t,r)
    if P is None: return t-1,1,0,0
    *_,K,L,J=P
    m=p**L
    f=(1,)+(0,)*(K-J)
    dist={f:0}
    todo=deque([f])
    best=t-1
    # Stop on the scalar upper bound; otherwise exhaust the budget.
    while todo:
        f=todo.popleft()
        best=high_test(p,t,P,f,best)
        if best==K: break
        if dist[f]==t: continue
        for a in range(1,m):
            g=add_factor(f,a,m)
            if g not in dist:
                dist[g]=dist[f]+1
                todo.append(g)
    return best,len(dist),t-J,K-J

def bounded_states(p,t,L,D):
    """Enumeration by multiplicity caps; useful when L is small."""
    m=p**L
    order=p**(L-1+digits(D,p)[1])
    start=(1,)+(0,)*D
    def visit(a,left,f):
        if a==m:
            yield f
            return
        for _ in range(min(left,order-1)+1):
            yield from visit(a+1,left,f)
            f=add_factor(f,a,m)
            left-=1
    yield from visit(1,t,start)

def all_bfs_states(p,t,L,D):
    m=p**L
    f=(1,)+(0,)*D
    data={f}
    frontier={f}
    for _ in range(t):
        frontier={add_factor(f,a,m) for f in frontier for a in range(1,m)}-data
        if not frontier: break
        data.update(frontier)
    return data

def pascal(E,p,r):
    """Independent minimum-basis check on all Taylor columns."""
    A=[[comb(e,j) for j in range(max(E)+1)] for e in E]
    cols=set(range(len(A[0])))
    prev=1
    selected=[]
    for i in range(len(E)):
        _,_,k,j=min((vp(A[j][k],p)+r*k,-k,k,j)
                    for j in range(i,len(E)) for k in cols if A[j][k])
        selected.append(k)
        cols.remove(k)
        A[i],A[j]=A[j],A[i]
        pivot=A[i][k]
        for j in range(i+1,len(E)):
            for l in cols:
                num=pivot*A[j][l]-A[j][k]*A[i][l]
                assert num%prev==0
                A[j][l]=num//prev
        prev=pivot
    return max(selected)

def brute_solve_checks():
    from itertools import product
    rng=Random(42)
    for p,L in [(2,1),(2,3),(3,2),(5,2)]:
        m=p**L
        for _ in range(50):
            A=[[rng.randrange(m) for i in range(3)] for j in range(3)]
            expected=any(all((a*x+b*y-c)%m==0 for a,b,c in A)
                         for x,y in product(range(m),repeat=2))
            assert solve(A,p,L)==expected

if __name__=='__main__':
    rng=Random(20261129)
    brute_solve_checks()
    count=high=0
    for p in (2,3,5,7):
        for M in (2,3,p,p+1):
            r=Q(M,p-1)
            for t in range(2,19):
                hi=params(p,t,r) is not None
                for _ in range(16):
                    E=sorted(rng.sample(range(2*t+9),t))
                    a,b=fixed(E,p,r),pascal(E,p,r)
                    assert a==b,(p,r,E,a,b)
                    assert fixed_counts({a:1 for a in E},p,r)==a
                    count+=1
                    high+=hi
    print('Pascal agreements:',count,'with a nontrivial high window:',high,flush=True)
    blocks=0
    for p,L in [(2,1),(2,2),(3,1),(5,1)]:
        for t in range(9):
            for D in range(1,6):
                assert set(bounded_states(p,t,L,D))==all_bfs_states(p,t,L,D)
                blocks+=1
    print('State sets checked by bounded multiplicities:',blocks,flush=True)
    for t,expected in [(31,32),(32,33),(33,33),(34,34),(35,34),(36,36),(48,49)]:
        a=global_max(2,t,Q(2))
        print('binary budget',t,':',a,flush=True)
        assert a[0]==expected,(t,a,expected)

    for t in [2**20,2**20+2,2**20+8]:
        P=params(2,t,Q(2))
        values=[fixed_counts({0:t-a,1:a},2,Q(2)) for a in [1,3,7,15,31]]
        print('compressed binary:',t, P and (t-P[-1],P[-3]-P[-1]),values)

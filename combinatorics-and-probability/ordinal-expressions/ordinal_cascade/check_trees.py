"""Exhaustive integer checks for sections 2, 3 and 5. Run without -O."""
from collections import Counter
from functools import cache
from math import comb
from pressure import normal

N = 12

@cache
def plane(n):
    if n==1:
        return ((),)
    return tuple((a,)+b for i in range(1,n) for a in plane(i) for b in plane(n-i))

@cache
def normalize(tree):
    kept=[]
    for child in reversed(tree):
        y=normalize(child)
        if not kept or y>=kept[-1]:
            kept.append(y)
    return tuple(reversed(kept))

@cache
def ht(tree):
    return 1+max(map(ht,tree),default=-1)

@cache
def size(tree):
    return 1+sum(map(size,tree))

@cache
def fringe(tree):
    ans=Counter([tree])
    for child in tree:
        ans.update(fringe(child))
    return ans

def check_decomposition(tree,x):
    if not tree: return
    k=next(i for i,a in enumerate(tree) if ht(a)==ht(tree)-1)
    left,mid,right=tree[:k],tree[k],tree[k+1:]
    assert size(tree)==size(left)+size(mid)+size(right)-1
    assert ht(left)<=ht(tree)-1 and ht(right)<=ht(tree)
    y=normalize(right)
    m=normalize(mid)
    alive=not y or m>=y[0]
    if not alive: assert ht(right)==ht(tree)
    rhs=fringe(y).copy()
    if alive: rhs.update(fringe(m))
    rhs[x]+=1
    rhs[y]-=1
    assert +rhs==fringe(x) and not -rhs

zero=(0,)*(N+1)
one=(1,)+(0,)*N
z=(0,1)+(0,)*(N-1)

def add(a,b):
    return tuple(x+y for x,y in zip(a,b))

def sub(a,b):
    return tuple(x-y for x,y in zip(a,b))

def mul(a,b):
    return tuple(sum(a[i]*b[j-i] for i in range(j+1)) for j in range(N+1))

@cache
def geom(l):
    assert l[0]==0
    a=[1]
    for k in range(1,N+1):
        a.append(sum(l[i]*a[k-i] for i in range(1,k+1)))
    return tuple(a)

@cache
def lex(x):
    if not x: return z,zero
    fy,ly=lex(x[0])
    fs,ls=lex(x[1:])
    return mul(mul(fy,fs),geom(ly)),mul(add(z,mul(fy,ls)),geom(ly))

def run():
    assert __debug__
    q=[one,one]
    for _ in range(N):
        q.append(sub(q[-1],mul(z,q[-2])))
    xs={x for m in range(1,N+1) for x in normal(m)}
    counts=[Counter()]
    print('n  inputs  answers  sum_L  sum_L_squared  sum_multiplicity_squared')
    for n in range(1,N+1):
        c=Counter()
        for tree in plane(n):
            x=normalize(tree)
            assert ht(x)==ht(tree) and x in xs
            check_decomposition(tree,x)
            c[x]+=1
        assert c.total()==comb(2*n-2,n-1)//n
        assert len(c)==1-n+sum(len(normal(m)) for m in range(1,n+1))
        counts.append(c)
        print(n,c.total(),len(c),sum(size(x)*v for x,v in c.items()),
              sum(size(x)**2*v for x,v in c.items()),sum(v*v for v in c.values()))
        if n==5: print('n=5 multiplicities indexed by shortest length:',
                       sorted((size(x),v) for x,v in c.items()))
    cumulative=zero
    for x in sorted(xs):
        f,l=lex(x)
        assert l==cumulative and f==tuple(c[x] for c in counts)
        assert min(mul(q[ht(x)],f))>=0
        cumulative=add(cumulative,f)
    print('Verified',sum(c.total() for c in counts),'inputs and',len(xs),'normal trees.')
    print('All integer checks passed.')
if __name__=='__main__': run()

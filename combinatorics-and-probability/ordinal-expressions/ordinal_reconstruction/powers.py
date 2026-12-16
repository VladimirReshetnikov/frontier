"""Exact finite checks for the paper. Python 3.10+, standard library."""
from functools import cache
from collections import Counter
from math import comb
from itertools import chain, pairwise

@cache
def size(t):
    return 1 + sum(map(size, t))

def add(a,b,sign=1):
    v = [0] * max(len(a),len(b))
    for i,x in enumerate(a): v[i] += x
    for i,x in enumerate(b): v[i] += sign*x
    while len(v)>1 and not v[-1]: v.pop()
    return tuple(v)

def mul(a,b):
    v = [0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            v[i+j] += x*y
    return tuple(v)

def shift(a,i):
    return (0,)*i+a

@cache
def poly(x):
    # D, P (both constant terms are 1).
    if not x: return (1,), (1,)
    y,s = x[0], x[1:]
    dy,py = poly(y)
    ds,ps = poly(s)
    return (mul(py,ds),add(mul(add(py,shift(dy,1),-1),ds),
                            shift(add(ds,ps,-1),size(y)),-1))

def inverse(a,k):
    c = [1]
    for i in range(1,k+1):
        c.append(-sum(x*c[i-j] for j,x in enumerate(a[1:i+1],1)))
    return tuple(c)

def direct(n):
    # Bracket by the final exponentiation. No polynomial recursion here.
    levels = [Counter(),Counter({():1})]
    for i in range(2,n+1):
        c = Counter()
        for j in range(1,i):
            for l,a in levels[j].items():
                for r,b in levels[i-j].items():
                    k = len(l)
                    while k and l[k-1]<r: k -= 1
                    c[l[:k]+(r,)] += a*b
        assert c.total()==comb(2*i-2,i-1)//i
        levels.append(c)
    return levels

def code(t):
    return '('+''.join(map(code,t))+')'

def decode(ge):
    # A partial binary code with 1 opening and 0 closing a vertex.
    # Each candidate is the least syntactically completed plane tree.
    # Compare only normal completions.
    stack = [[]]
    while True:
        test = ()
        valid = True
        for v in reversed(stack):
            if v and v[-1]<test:
                valid=False
                break
            test=tuple(v)+(test,)
        if valid and ge(test):
            stack.append([])
        else:
            v = tuple(stack.pop())
            if not stack: return v
            stack[-1].append(v)

def root_bin(t,bits=64):
    # Strict upper rounding of the scaled growth rate. Evaluate reciprocal
    # polynomial in integers. Do not use signs below a second root.
    if not t: return 0
    scale = 1<<bits
    # Recursive test for x > lambda(t) after scaling, so that no extraneous zero
    # of the reciprocal polynomial can be mistaken for the largest.
    def ge(x,t):
        if not t: return x>0
        if not ge(x,t[0]): return False
        v=0
        for j,c in enumerate(poly(t)[1]):
            v = v*x+(c<<(j*bits))
        return v>0
    lo,hi=0,4*scale
    while lo<hi:
        mid=(lo+hi)//2
        if ge(mid,t): hi=mid
        else: lo=mid+1
    return hi  # upper bound, error <= 1 unit

def run():
    assert __debug__
    f = direct(15)
    levels=[[]]+[[x for x in d if size(x)==m] for m,d in enumerate(f[1:],1)]
    trees=sorted(chain.from_iterable(levels[1:13]))
    for x in chain.from_iterable(levels):
        m=size(x)
        d,p=poly(x)
        assert len(p)<=m and len(d)<=max(1,m-1)
        assert inverse(d,15-m)==tuple(f[m+i][x] for i in range(16-m))
        if m<=12:
            assert decode(lambda z: x>=z)==x
            assert poly(x+((),))[1]==add(p,shift((1,),m),-1)
            core = list(x)
            while core and core[-1]==(): core.pop()
            y = tuple(core)+(((),),)
            assert poly(y)[1]==add(mul((1,-1),p),shift((1,),m),-1)
    print("m  shortest  all  distinct prefixes of lengths m-3, m-2")
    for m in range(3,16):
        row=levels[m]
        full={inverse(poly(t)[0],m-2) for t in row}
        short={v[:-1] for v in full}
        assert len(full)==len(row) and len(short)==len(full)-len(levels[m-2])
        for x in row:
            z=poly(x)[1]
            assert (z[-1] if len(z)==m else 0)==-int(x[-1]==())
        print(m,len(row),len(f[m]),len(short),len(full))
    bits=68
    rate={x:root_bin(x,bits) for x in trees}
    assert all(rate[x]+2<rate[y] for x,y in pairwise(trees))
    print("m  min gap among sizes <=m   lower and upper trees")
    for m in range(3,13):
        row=[x for x in trees if size(x)<=m]
        gaps=sorted((rate[y]-rate[x],x,y) for x,y in pairwise(row))
        g,x,y=gaps[0]
        assert g+2<gaps[1][0]
        print(m,'%.10g'%(g/2**bits),code(x),code(y))
    print("inputs through 15:",sum(d.total() for d in f))
    print("growth rates through 12:",len(trees))

if __name__=="__main__": run()

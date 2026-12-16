"""Exact finite checks for Fluctuations and extremal gaps for ordinal powers.
Python 3.10+, no dependencies. Tuples encode normal trees. Coefficients
are in ascending order. All comparisons of small gaps use integers.
"""
from math import comb, log, sqrt
from collections import Counter
from functools import cache
from itertools import pairwise
from fractions import Fraction as F

@cache
def size(x):
    return 1 + sum(map(size,x))

@cache
def height(x):
    return 1 + max(map(height,x),default=-1)

def counts(n):
    # Direct multiplication of distributions at the outermost power.
    rows = [Counter(), Counter({():1})]
    for k in range(2,n+1):
        row=Counter()
        for j in range(1,k):
            for x,m in rows[j].items():
                for y,v in rows[k-j].items():
                    i=len(x)
                    while i and x[i-1]<y:
                        i-=1
                    row[x[:i]+(y,)]+=m*v
        assert row.total()==comb(2*k-2,k-1)//k
        rows.append(row)
    return rows

def plus(a,b,d=1):
    c=[0]*max(len(a),len(b))
    for i,v in enumerate(a): c[i]+=v
    for i,v in enumerate(b): c[i]+=d*v
    while len(c)>1 and not c[-1]: c.pop()
    return tuple(c)

def mul(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,v in enumerate(a):
        for j,w in enumerate(b):
            c[i+j]+=v*w
    return tuple(c)

def shift(a,k):
    return (0,)*k+a

@cache
def polys(x):
    if not x: return (1,),(1,)
    y=x[0]
    d,p=polys(y)
    e,q=polys(x[1:])
    return mul(p,e),plus(mul(plus(p,shift(d,1),-1),e),
                         shift(plus(e,q,-1),size(y)),-1)

@cache
def Q(k):
    return tuple((-1)**j*comb(k-j,j) for j in range(k//2+1))

def coefficients(d,k):
    a=[1]
    for j in range(1,k+1):
        a.append(-sum(d[r]*a[j-r] for r in range(1,min(j+1,len(d)))))
    return a

def critical(x):
    d,p=polys(x)
    def at(a):
        return sum(F(v,4**i) for i,v in enumerate(a))
    return 2*F(1,4**size(x))/at(d),at(p)/at(d)

@cache
def rate(x,bits=64):
    # A strict dyadic upper bound minus at most one unit contains lambda.
    # A trial must exceed every child rate before the polynomial sign
    # test. A positive sign then certifies that the first zero is ahead.
    if not x: return 0
    lo=rate(x[0],bits)
    hi=4<<bits
    coef=tuple(c<<(j*bits) for j,c in enumerate(polys(x)[1]))
    while lo<hi:
        t=(lo+hi)//2
        v=0
        for c in coef: v=v*t+c
        if v>0: hi=t
        else: lo=t+1
    return lo

def starpair(m,h):
    if h<2 or h>m-3: return None
    x=((),)*(m-h-2)
    for _ in range(h-2): x=(x,)
    return (x,(),()),(x,((),))

def gap(trees):
    a=sorted((rate(y)-rate(x),x,y) for x,y in pairwise(trees))
    if len(a)>1: assert a[1][0]-a[0][0]>2, (a[0],a[1])
    assert a[0][0]>1
    g,x,y=a[0]
    return x,y,g

def verify_star(x):
    h=height(x)
    if h<2: return 0
    a=[]
    y=x
    while y:
        if any(y[1:]): return 0
        a.append(len(y)-1)
        y=y[0]
    a.reverse()
    s=0
    b=Q(h+2)
    for j in range(1,h):
        s+=a[j-1]
        b=plus(b,shift(Q(h+1-j),j+1+s))
    assert plus(b,shift((1,),size(x)))==mul((1,-1),polys(x)[1])
    tail=len(x)
    while tail and not x[tail-1]: tail-=1
    assert polys(x[:tail]+(((),),))[1]==b
    return 1

def verify_mixture(X):
    # Check the path decomposition at the critical radius using
    # a product over side trees and the path denominator separately.
    T=X
    prod=F(1)
    while T:
        S=T[1:]
        prod*=critical(S)[0]
        T=T[0]
    p,_=critical(X)
    J=F(1)
    T=X
    while T:
        T=T[0]
        J*=critical(T)[1]
    assert p==F(2,4**(height(X)+1))*2**height(X)*prod/J
    return prod

def check():
    assert __debug__
    n=13
    rows=counts(n)
    alltrees=sorted(set().union(*rows))
    stars=0
    for t in alltrees:
        k=size(t)
        d,p=polys(t)
        assert coefficients(d,n-k)==[rows[j][t] for j in range(k,n+1)]
        stars+=verify_star(t)
        pt,_=critical(t)
        mass=F(1,2)
        for y in t:
            py,r=critical(y)
            mass*=py/(2*r)
        assert mass==pt
        if k<=10: verify_mixture(t)
    print('normal trees',len(alltrees),'star-side tests',stars)
    print('m, mode heights, minimizing heights (at most / exact), prescribed pair? (both), dyadic gap numerators')
    for m in range(3,n+1):
        x,y,g=gap([t for t in alltrees if size(t)<=m])
        u,v,j=gap([t for t in alltrees if size(t)==m])
        peak=max(rows[m].values())
        modes=sorted({height(t) for t,c in rows[m].items() if c==peak})
        print(m, modes, height(x),height(u),
              (x,y)==(u,v)==starpair(m,height(x)),g,j)
    print('n, answers, Corr(L,I), regression slope, residual variance at best affine fit')
    for n in range(5,len(rows)):
        den=rows[n].total()
        r=[(size(x),log(den/c),c/den) for x,c in rows[n].items()]
        a=sum(p*u for u,v,p in r)
        b=sum(p*v for u,v,p in r)
        s=sum(p*(u-a)**2 for u,v,p in r)
        t=sum(p*(v-b)**2 for u,v,p in r)
        c=sum(p*(u-a)*(v-b) for u,v,p in r)
        print(n,len(r),*(round(z,7) for z in (c/sqrt(s*t),c/s,t-c*c/s)))

if __name__=='__main__': check()

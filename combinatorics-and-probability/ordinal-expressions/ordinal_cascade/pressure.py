"""Certified fixed-order entropy rates. Uses interval arithmetic from certify.py."""
from functools import cache
from math import isqrt
from certify import D,I,F,exact,zero,one,exp_iv,up

@cache
def normal(n):
    if n==1: return [()]
    return [(u,)+s for i in range(1,n) for u in normal(i)
                   for s in normal(n-i) if not s or u>=s[0]]

def height(x):
    return 1+height(x[0]) if x else 0

def ipow(x,n):
    y=one
    while n:
        if n%2: y=y*x
        x=x*x
        n//=2
    return y

def fractional(x,q):
    p,t=q.numerator,q.denominator
    while t>1:
        assert t%2==0 and x.lo>=0
        x=I(isqrt(x.lo*D),isqrt(x.hi*D)+1)
        t//=2
    return ipow(x,p)

def certify(q,P0,K=11,lower_only=False):
    P=exact(P0)
    r=P*(one-P)
    @cache
    def series(x):
        if not x: return zero,r
        l,f=series(x[0])
        a,b=series(x[1:])
        c=(one-l).inv()
        return (r+f*a)*c,f*b*c
    pq=fractional(P,q)
    hsum=r
    y=d=pq
    for h in range(10000):
        if y.lo>D: return 'diverges',h
        gap=one-y
        if (not lower_only and gap.lo>0 and d.hi*100<(gap*gap).lo
                and ipow(pq,h+1).hi*100<gap.lo):
            return 'converges',h
        next_hsum=r*(one-hsum).inv()
        lo=fractional(hsum*P.inv(),q)
        hi=fractional(next_hsum*P.inv(),q)*(one-ipow(pq,max(h+1,K+1))).inv()
        explicit=one
        tail=d
        for n in range(h+1,K+1):
            for x in normal(n):
                if height(x)!=h:continue
                l,f=series(x)
                tail=tail-fractional(f*P*r.inv(),q)
                explicit=explicit*(one-fractional(f*(one-l).inv(),q)).inv()
        tail=I(max(0,tail.lo),tail.hi)
        if lower_only and h>=K:
            y,d,tail,hi=I(y.lo),I(d.lo),I(tail.lo),I(lo.lo)
        ratio=explicit*exp_iv(tail*I(lo.lo,hi.hi))
        diff=ratio-one
        d=y*I(max(0,diff.lo),diff.hi)
        y=y+d
        hsum=next_hsum
    raise RuntimeError("test inconclusive")

def rate(q,p):
    # -log(4p(1-p)) via 2 atanh, enclosed by a geometric tail.
    P=exact(p)
    v=(P*(one-P)).scale(4)
    t=(one-v)*(one+v).inv()
    t2=t*t
    z=zero
    u=t
    for j in range(500):
        z=z+u.div(2*j+1)
        u=u*t2
    z=z+I(0,(u.div(1001)*(one-t2).inv()).hi)
    return z.scale(2)*exact(q/(1-q))

cases=[
    (F(1,4),'0.013177','0.013179'),
    (F(1,2),'0.121313','0.121318'),
    (F(3,4),'0.27410','0.27414'),
    (F(7,8),'0.36094','0.36112')]
if __name__=='__main__':
    assert __debug__
    for q,pmin,pmax in cases:
        a=certify(q,pmin)
        b=certify(q,pmax,lower_only=True)
        print(q,pmin,a,pmax,b)
        assert a[0]=='converges' and b[0]=='diverges'
        low=rate(q,pmax).lo*10**6//D
        high=up(rate(q,pmin).hi*10**6,D)
        print("Entropy rate in millionths:",low,high)

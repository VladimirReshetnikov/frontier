"""Rational enclosure proof for the local inequalities in unknot_trees.tex.
Python 3.10+, no third-party dependencies. Run without -O.
Every comparison uses integers or Fraction. Decimals are for display only.
"""
from fractions import Fraction as F
from functools import lru_cache
assert __debug__
if not __debug__:
    raise RuntimeError("Enable assertions")

def atanh_log(x):
    assert 1 <= x <= 2
    t=(x-1)/(x+1)
    # floor each positive summand, then bound all roundoff and the tail
    scale=10**22
    a,b=t.numerator,t.denominator
    A,B=a,b
    s=0
    for j in range(22):
        s+=(2*A*scale)//((2*j+1)*B)
        A*=a*a
        B*=b*b
    # tail <= 2*(1/3)^45 / (45*(1-1/9)) < 1/10^22
    return F(s,scale), F(s+23,scale)
L2,U2=atanh_log(F(2))
@lru_cache(None)
def logbounds(x):
    x=F(x)
    assert x>0
    n=x.numerator.bit_length()-x.denominator.bit_length()
    x*=F(2)**(-n)
    if x<1:
        n-=1
        x*=2
    lo,hi=atanh_log(x)
    return lo+min(n*L2,n*U2),hi+max(n*L2,n*U2)
def L(x): return logbounds(x)[0]
def U(x): return logbounds(x)[1]
def C(x): return (1+x)*L(1+x)-x*U(x)
def Cup(x): return (1+x)*U(1+x)-x*L(x)
a,b=F(1,80),F(1,728)
gamma=a+4*b
lam=2*a+6*b
t=F(1,8)+2*lam
u=(1+t+lam)/2
v=(t-lam)/2
slope=-F(23,100)
base=L(F(27,8))/2+lam*L(9)
def budget(d):
    if d==2: return F(9,1000)
    if d==4: return F(0)
    if d<=5: return F(15,10000)
    if d<=8: return F(7,1000)
    if d<=37: return F(15,1000)
    return F(191,1000)
def low(d):
    h=F(1,d)
    goal=base/2+slope*(h-F(1,4))-budget(d)
    def bound(x,y):
        return u*U(1+y)+v*U(y)-(t+h)*L(x+h)
    def der(x):
        return (u+v-t-h)*x*x+((u+v)*h+v-t-h)*x+v*h
    R=min(F(1),3*h)
    if d==4:
        assert der(F(1,8))==0 and u+v-t-h>0
        assert der(F(1,4))<0 and bound(R,R)<goal
        return 1
    # Interval bisection. The right endpoint of a box is positive.
    def rec(x,y,i):
        if bound(x,y) < goal: return 1
        assert i<32,(d,x,y)
        m=(x+y)/2
        return rec(x,m,i+1)+rec(m,y,i+1)
    return rec(F(0),R,0)

Z=F(1,38)
def both_high():
    # H <= z log(1/z) + z max(0,3u-log4)+v by convexity.
    H=Z*(U(38)+max(0,3*u-L(4)))+v
    assert 2*H<base+slope*(2*Z-F(1,2))-2*budget(38)
def mixed(d):
    h=F(1,d)
    goal=base+slope*(h-F(1,2))-budget(d)-budget(38)
    def rec(box,i):
        (s,S),(y,Y),(z,w)=box
        # s = mean r at the low end, y = mean r / z at the high end.
        # z = reciprocal high degree. log(1+r) <= r.
        A=-h*L(s+h)+u*S/(1+S)+v
        B=w*U(1/w)-z*L(1+y)+u*Y*w/(1+Y*w)+v
        g=u/(1+S)+v/S+u/(1+Y*w)-1
        c=v/Y+min(z*g,w*g)
        assert c>0
        # r(1+r)=(s+h)(1+y)z, r <= 3z.
        loss=c*(s+h)*(1+y)/(1+3*w)
        if A+B-loss-slope*w < goal: return 1
        assert i<72,(d,box)
        j=i%3
        p,q=box[j]
        return sum(rec(box[:j]+(pair,)+box[j+1:],i+1)
                   for pair in [(p,(p+q)/2),((p+q)/2,q)])
    return rec(((F(0),min(3*h,F(1))),(F(0),F(3)),(F(0),Z)),0)

def faces():
    A=Cup(a)+4*b*U(81)
    J=2*Cup(b)-4*b*L(81)
    assert 2*A < F(183,1000)
    assert J<-F(329,100000)
    for k in range(9):
        if k==4: continue
        err=2*(Cup(a)+max((4-k)*b*L(81),(4-k)*b*U(81))-C(gamma-k*b))
        assert err<F(29,10000)
        if k<4: assert err<F(54,100000)*(4-k)
        if k==0: assert err<F(21,10000)
    assert J+2*F(54,100000)+2*b*U(25)<F(67,10000)
    assert 2*b*U(F(37,5))<F(56,10000)
    # The budget covers all possible primal degree and dual face charges.
    for d in range(2,39):
        vertex=(F(183,1000) if d==38 else F(67,10000) if d==2
                else F(56,10000) if d>=6 else 0)
        face=(F(67,10000)+F(21,10000)/d if d>=9 else
              0 if d==4 else F(29,10000)/d)
        assert vertex+face<=budget(d),(d,vertex+face)
    upper=U(F(27,8))/2-L(F(81,80))-2*L(F(729,728))
    lower=L(F(27,8))/2-U(F(81,80))-2*U(F(729,728))
    assert lower>U(3)/2 and upper<L(F(180947,100000))
    assert 2*upper<L(F(327416,100000))
    assert F(9,4)*upper<L(F(379741,100000))

if __name__=='__main__':
    faces()
    both_high()
    print("Face, rounding and high-high inequalities verified")
    lo=sum(low(d) for d in range(2,38))
    print("Low degree boxes including the analytic d=4 case:",lo,flush=True)
    counts={d:mixed(d) for d in range(2,38)}
    print("Mixed edge boxes by low degree:",counts)
    print("Mixed edge leaves:",sum(counts.values()))
    print("All local bounds verified with rational enclosures.")

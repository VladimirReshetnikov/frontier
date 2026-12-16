"""Adapted from ordinal_cascade/certify.py. Rigorous enclosure of the boundary parameter. Python 3.10+, standard library.
All bounds use integer arithmetic. Run without -O.
"""
from math import isqrt
from fractions import Fraction as F

D = 10**75

def up(n,d):
    return -((-n)//d)

class I:
    __slots__ = ('lo','hi')
    def __init__(self,a,b=None):
        self.lo=a
        self.hi=a if b is None else b
        assert self.lo<=self.hi
    def __add__(self,y):
        return I(self.lo+y.lo,self.hi+y.hi)
    def __neg__(self):
        return I(-self.hi,-self.lo)
    def __sub__(self,y):
        return self+(-y)
    def __mul__(self,y):
        a,b,c,d=self.lo,self.hi,y.lo,y.hi
        if a>=0 and c>=0:
            return I(a*c//D,up(b*d,D))
        v=(a*c,a*d,b*c,b*d)
        return I(min(v)//D,up(max(v),D))
    def div(self,m):
        assert m>0
        return I(self.lo//m,up(self.hi,m))
    def scale(self,m):
        return I(self.lo*m,self.hi*m) if m>=0 else I(self.hi*m,self.lo*m)
    def inv(self):
        assert self.lo>0
        return I(D*D//self.hi,up(D*D,self.lo))
    def __repr__(self):
        return '[%.15g, %.15g]'%(self.lo/D,self.hi/D)

def exact(f):
    r=F(f)*D
    return I(r.numerator//r.denominator,up(r.numerator,r.denominator))

one,zero=I(D),I(0)
two=one.scale(2)

def exp_pos(x):
    # Taylor at x/128 <= 1, 60 terms beyond the constant.
    assert x.lo>=0 and x.hi<=128*D
    a=x.div(128)
    u,s=one,one
    for j in range(1,61):
        u=(u*a).div(j)
        s=s+u
    s=s+I(0,up(2*u.hi,61))
    for _ in range(7):
        s=s*s
    return s

def exp_iv(x):
    assert x.lo>=0
    if x.lo==x.hi: return exp_pos(x)
    return I(exp_pos(I(x.lo)).lo,exp_pos(I(x.hi)).hi)

def phi_and_power(k):
    v=isqrt(5*D*D)
    p=(one+I(v,v+1)).div(2)
    # log 2 by twice the atanh series at 1/3.
    s=sum((F(2,(2*j+1)*3**(2*j+1)) for j in range(85)),F(0))
    log2=exact(s)+I(0,exact(F(3,171*3**171)).hi)
    return p,exp_iv((p*log2).scale(k)).inv()

def data(x,g):
    t=exp_iv(x.scale(2))
    c=(t-one).inv()
    return exp_iv(g),(t*c*c).scale(4),one+c.scale(2)

def prod(a,b,i):
    s=zero
    for j in range(i+1):
        s=s+a[j]*b[i-j]
    return s

def jet(x,g,p,order):
    # Taylor coefficients of g and p=g' at x, from
    # g'=p, p'=a(e-1), e'=pe, a'=-2ab, b'=-a
    e,a,b=data(x,g)
    E,A,B,G,P=[e],[a],[b],[g],[p]
    for i in range(order):
        G.append(P[i].div(i+1))
        P.append((prod(A,E,i)-A[i]).div(i+1))
        E.append(prod(P,E,i).div(i+1))
        A.append(prod(A,B,i).scale(-2).div(i+1))
        B.append((-A[i]).div(i+1))
    return G,P

def advance(x,g,p,step,m):
    # The true solution is convex, g and p increasing. Prove a box by
    # a strict upper bound on the integrated acceleration before exit.
    assert g.lo>0 and p.lo>0
    ptop=I(p.hi).scale(2)
    gtop=I(g.hi)+ptop*step
    a=data(x,g)[1]
    assert (p+step*a*(exp_iv(gtop)-one)).hi<ptop.lo
    gx=I(g.lo,gtop.hi)
    px=I(p.lo,ptop.hi)
    G,P=jet(x,g,p,m-1)
    R,S=jet(I(x.lo,(x+step).hi),gx,px,m)
    ng,np=R[m],S[m]
    for i in range(m-1,-1,-1):
        ng=ng*step+G[i]
        np=np*step+P[i]
    return x+step,ng,np

def shoot(theta,k=27,m=20,steps=40):
    ph,u=phi_and_power(k)
    x=one.div(2**k)
    gap=I(-D,D)*u*u
    g=theta*u+gap
    p=(ph*(theta*u+gap.scale(2))).scale(2**k)
    for j in range(-k,4):
        step=exact(F(2)**j/steps)
        for _ in range(steps):
            x,g,p=advance(x,g,p,step,m)
    assert x.lo==x.hi==16*D
    e,a,b=data(x,g)
    wprime=p-b.scale(2)
    assert wprime.hi<0
    energy=wprime*wprime-(e*a).scale(2)
    lower=energy-((b-one)*(-wprime)).scale(2)
    print("theta",theta,"energy",energy,"safe lower bound",lower)
    return energy.hi<0,lower.lo>0

if __name__=='__main__':
    assert __debug__
    assert shoot(exact("0.51186587697"))[1]
    assert shoot(exact("0.51186587699"))[0]
    print("Certified 0.51186587697 < theta_* < 0.51186587699")

"""Exact tilted diagonal certificate. No floating-point acceptance tests."""
from fractions import Fraction as F
from math import isqrt
from decimal import Decimal, getcontext
getcontext().prec=35

def sqrt_floor(x,den=10**10):
    n=isqrt((x.numerator*den*den)//x.denominator)
    y=F(n,den)
    assert y*y<=x and (y+F(1,den))**2>x
    return y

def ceil_fraction(x,den=10**9):
    return F(-(-x.numerator*den//x.denominator),den)

def sqrt_ceil(x,den=10**9):
    y=sqrt_floor(x,den)
    return y if y*y==x else y+F(1,den)

def dec(x):return str(Decimal(x.numerator)/Decimal(x.denominator))

def wc(beta,m,h):
    A=(1+beta*m)**3
    den=3*((1+beta)*(1+2*beta)-(A-beta**3)*h/3)
    assert den>0
    return 2*A*(m*m+m+1)/den

def certify(e,d,x,y,mu,quiet=False,beta=F(9,5),W0=F(457,100),M=F(443,200)):
    E=F(7,100)
    assert 0<d<e<=E and (3+e)/2<M<3
    q=e-d; m=1+q/3
    W=W0; boot=[]
    for _ in range(4):
        H=sqrt_ceil(F(2,3)*W*q)
        assert H*H>=F(2,3)*W*q
        bound=wc(beta,m,H)
        newW=ceil_fraction(bound)
        assert newW>=bound
        boot.append((H,newW))
        W=min(W,newW)
    C=(beta**3*(m*m+m+1)/3+beta**2*W/2)/((1+beta)**3-beta**3)
    c1=ceil_fraction(C)
    P=1-c1*q
    assert P>0 and c1>=C
    c=P/(x*y);a1=c/x;a2=c/y
    assert a1*a2*P==c**3
    assert 0<a1<1 and 0<a2<1 and mu>0
    assert (1-a2)*mu<3-M
    b1=sqrt_floor((1-a1)*mu*M)
    b2=sqrt_floor((1-a2)*mu*(3+e-M))
    diagonal=(3+e+3*mu-3*c-2*b1-2*b2)/(1+beta*mu)
    margin=d-diagonal
    if not quiet:
      for name,val in locals().copy().items():
        if isinstance(val,F):print(name,str(val),dec(val))
      print('bootstrap',[[str(h),str(w)] for h,w in boot])
      print('PASSED',margin>0)
    return {'e':e,'d':d,'q':q,'x':x,'y':y,'mu':mu,'c1':c1,'P':P,'c':c,'a1':a1,'a2':a2,'b1':b1,'b2':b2,'bound':diagonal,'margin':margin,'bootstrap':boot}

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('--e',default='0.06756');p.add_argument('--d',default='0.0631969')
    p.add_argument('--x',default='1.09256');p.add_argument('--y',default='0.99263');p.add_argument('--mu',default='0.08552')
    a=p.parse_args()
    result=certify(*map(F,(a.e,a.d,a.x,a.y,a.mu)))
    assert result['margin']>0

"""Rational certificate for the two ends of the Otter radius bracket."""
from fractions import Fraction as Q
from math import factorial

N=64
t=[0,1]
b=[0]
for n in range(1,N+1):
    b.append(sum(d*t[d] for d in range(1,n+1) if n%d==0))
    v=sum(b[i]*t[n+1-i] for i in range(1,n+1))
    assert v%n==0
    t.append(v//n)

def bounds(x):
    # Outward truncation of the positive sum for D(x).
    scale=10**30
    p,q=x.numerator,x.denominator
    floor_sum=sum((scale*t[n]*p**(n*j))//(j*q**(n*j))
                  for n in range(1,N+1) for j in range(2,N+1))
    a=1+Q(floor_sum,scale)
    rem1=(4*x*x)**(N+1)/(4*(1-4*x*x)*(1-x))
    rem2=x**(N+1)/((1-x)*(1-4*x**(N+1)))
    assert rem1+rem2<Q(1,10**20)
    u=a+Q(N*N,scale)+Q(1,10**20)
    assert u<2
    def poly(y):
        v=Q(1)
        for k in range(80,0,-1): v=1+v*y/k
        return v
    return x*poly(a)-1,x*(poly(u)+Q(2**82,factorial(81)))-1

if __name__=="__main__":
    assert __debug__
    for i,s in enumerate(('0.3383218568992076','0.3383218568992078')):
        a,b=bounds(Q(s))
        assert (b<0 if i==0 else a>0)
        print(s,'scaled residual enclosed between integers (units 1e-19):',
              (10**19*a)//1,-((-10**19*b)//1))

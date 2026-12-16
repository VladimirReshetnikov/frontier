"""Exact certificate and evaluator for the Barnes G cubic series (stdlib only)."""
from fractions import Fraction as Q
from math import comb
from functools import lru_cache
import argparse

@lru_cache(None)
def coefficients(s, kmax):
    a=[Q(1,s-1)]
    for k in range(1,kmax+1):
        a.append(-sum(a[i]*Q(comb(s+2*k-1,2*(k-i)+1),4**(k-i))
                      for i in range(k))/(s-1+2*k))
    return tuple(a)

@lru_cache(None)
def residual(s,k):
    H=s-1+2*k
    def power(m):
        return [Q(comb(m,j)*(-1)**(m-j),4**(m-j)) for j in range(m+1)]
    p=[-z for z in power(H)]
    for i,c in enumerate(coefficients(s,k)):
        h=s-1+2*i
        u=power(H-h)
        for l in range((h-1)//2+1):
            shift=(s+h-2*l-1)//2
            m=c*Q(comb(h,2*l+1),4**l)
            for j,z in enumerate(u):
                p[shift+j]+=m*z
    D=H-k-1
    assert not any(p[D+1:])
    return H,tuple(p[:D+1])

def cap(s,n,k):
    H,p=residual(s,k)
    V=Q((n+2)**2)
    W=1/V
    m=Q(0)
    for c in p:
        m=m*W+abs(c)
    return m/(1-W/4)**H

def envelope(n,k):
    return 2*(cap(2,n,k)+cap(3,n,k))/(2*k+3)

def phi(s,u,k):
    return sum(c/u**(s-1+2*i) for i,c in enumerate(coefficients(s,k)))

def endpoint(x,u,k):
    r=1/u**2
    m=Q(0)
    B=(x-1)/(2*u)
    for i,c in reversed(list(enumerate(coefficients(2,k)))):
        m=m*r+c*(1-(2*i+1)*B)
    return 2*m/u

def row(n,x):
    return 2*(n+1)/(x+n)**3

N,K=19,21

def precision_certificate(n,k,caps,bits):
    assert all(cap(s,n,k)<=c for s,c in zip((2,3),caps))
    h=2*k+3
    assert caps[1]<=(h+1)*caps[0]
    assert 2*Q(caps[0],h)/Q(2*n+3,2)**h<Q(1,2**bits)

def value(x,k=K):
    x=Q(x)
    if x<1:
        raise ValueError("require x >= 1")
    return sum(row(i,x) for i in range(N+1))+endpoint(x,x+N+Q(1,2),k)

def sample(x):
    scale=2**129
    return Q(round(value(x)*scale),scale)

def check():
    assert all(2*v==(2*i+1)*u for i,(u,v) in
               enumerate(zip(coefficients(2,K),coefficients(3,K))))
    caps=(2**71,2**76)
    precision_certificate(N,K,caps,129)
    precision_certificate(N,22,(2**77,2**82),132)
    h=2*K+3
    xs=[Q(t) for t in ('1','11/10','3/2','2','7/3','19/5','100','1005/7','1000')]
    U=2*Q(caps[0],h)
    W=2*Q(caps[1],h+1)
    nb=nr=0
    for x in xs:
        a=x+N+Q(1,2)
        exact=Q(0)
        E=endpoint(x,a,K)
        assert E==2*(phi(2,a,K)-(x-1)*phi(3,a,K))
        for L in range(1,97):
            exact+=row(N+L,x)
            b=a+L
            assert abs(exact-E+endpoint(x,b,K))<=U*(a**-h-b**-h)+W*(x-1)*(a**(-h-1)-b**(-h-1))
            nb+=1
        for i in range(1,9):
            t=x+N+i
            for s in (2,3):
                H,p=residual(s,K)
                v=t*t
                direct=(phi(s,t-Q(1,2),K)-phi(s,t+Q(1,2),K)-t**-s)
                assert direct==sum(c*v**j for j,c in enumerate(p))/(t**s*(v-Q(1,4))**H)
                nr+=1
    # Independent enclosure at x=1: 2*zeta(2)=pi^2/3.
    def atan_bounds(d):
        y=Q(1,d)
        hi=sum((-1)**i*y**(2*i+1)/(2*i+1) for i in range(61))
        return hi-y**123/123,hi
    al,ah=atan_bounds(5)
    bl,bh=atan_bounds(239)
    lo,hi=16*al-4*bh,16*ah-4*bl
    for k,bits in ((K,129),(22,132)):
        v=value(1,k)
        assert v-Q(1,2**bits)<lo**2/3<hi**2/3<v+Q(1,2**bits)
    print(f"Verified both caps, {nb} finite block enclosures, {nr} residual identities, and independent x=1 enclosure.")

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('x',nargs='?')
    args=p.parse_args()
    if args.x is None:
        check()
    else:
        print(sample(args.x))


#!/usr/bin/env python3
"""Exact local diagonal certificates with retained mean and loss coefficient.

The mathematical proof is the tilted weighted-AM--GM diagonal lemma from
Local Envelopes. The variance coefficient is the new mean-retention lemma,
and the ordinary-product loss coefficient is bounded at m=1 using a
positive-coefficient derivative polynomial. All acceptance uses Fraction.
"""
from fractions import Fraction as F
from math import isqrt
import json

BETA=F(5,2)
E=F(7,100)
W0=F(571801,100000)

def round_up(x,den=10**12):
    return F(-(-x.numerator*den//x.denominator),den)

def sqrt_floor(x,den=10**12):
    assert x>=0
    n=isqrt(x.numerator*den*den//x.denominator)
    y=F(n,den)
    assert y*y<=x<(y+F(1,den))**2
    return y

def sqrt_ceil(x,den=10**12):
    y=sqrt_floor(x,den)
    return y if y*y==x else y+F(1,den)

def sharp_wc(H):
    assert 0<=H<=F(1,2)
    C=(1+BETA)*(1+2*BETA)
    D=(1+BETA)**3-BETA**3
    den=C-D*H/3
    assert den>0
    return 2*(1+BETA)**3/den

def local_variance(q,steps=6):
    assert 0<=q<=E
    w=W0; result=[]
    for _ in range(steps):
        H=sqrt_ceil(F(2,3)*w*q)
        assert H<=F(1,2)
        bound=sharp_wc(H)
        nxt=round_up(bound)
        assert nxt>=bound
        result.append({'w_old':str(w),'H':str(H),'w_new':str(nxt)})
        w=min(w,nxt)
    return w,result

def poly_add(a,b):
    c=[F(0)]*max(len(a),len(b))
    for i,v in enumerate(a):c[i]+=v
    for i,v in enumerate(b):c[i]+=v
    while len(c)>1 and not c[-1]:c.pop()
    return c

def poly_scale(a,r):return [r*v for v in a]

def poly_mul(a,b):
    c=[F(0)]*(len(a)+len(b)-1)
    for i,v in enumerate(a):
        for j,w in enumerate(b):c[i+j]+=v*w
    return c

def poly_derivative(a):return [i*v for i,v in enumerate(a)][1:]

def product_coefficient(w):
    # N'D-ND'<0: the coefficients of D'N-DN' in t=m-1 are
    # 64625/64+18375*w/64,169625/96+13125*w/32,
    # 81875/64+9375*w/64,15625/32,15625/192, all positive.
    derivative=[F(64625,64)+F(18375,64)*w,F(169625,96)+F(13125,32)*w,
                F(81875,64)+F(9375,64)*w,F(15625,32),F(15625,192)]
    assert min(derivative)>0
    m=[F(1),F(1)]
    A=poly_add([F(1)],poly_scale(m,BETA))
    D=poly_add(poly_mul(poly_mul(A,A),A),[-BETA**3])
    N=poly_add(poly_scale(poly_add(poly_add(poly_mul(m,m),m),[F(1)]),BETA**3/3),[BETA**2*w/2])
    actual=poly_add(poly_mul(poly_derivative(D),N),poly_scale(poly_mul(D,poly_derivative(N)),F(-1)))
    assert actual==derivative
    return (BETA**3+BETA**2*w/2)/((1+BETA)**3-BETA**3),derivative

def certify(e,d,M,x,y,mu):
    e,d,M,x,y,mu=map(F,(e,d,M,x,y,mu))
    assert 0<d<e<=E and (3+e)/2<M<3
    assert x>0 and y>0 and mu>0
    q=e-d
    w,boot=local_variance(q)
    c1,derivative=product_coefficient(w)
    P=1-c1*q
    assert P>0
    c=P/(x*y);a1=c/x;a2=c/y
    assert a1*a2*P==c**3 and 0<a1<1 and 0<a2<1
    assert (1-a2)*mu<3-M
    b1=sqrt_floor((1-a1)*mu*M)
    b2=sqrt_floor((1-a2)*mu*(3+e-M))
    bound=(3+e+3*mu-3*c-2*b1-2*b2)/(1+BETA*mu)
    margin=d-bound
    assert margin>0, str(margin)
    return {**{k:str(v) for k,v in locals().copy().items() if isinstance(v,F)},
            'bootstrap':boot,'product_derivative':[str(v) for v in derivative],'status':'PASS'}

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser(description=__doc__)
    for x in ['e','d','M','x','y','mu']:p.add_argument('--'+x,required=True)
    p.add_argument('--output')
    a=p.parse_args()
    r=certify(a.e,a.d,a.M,a.x,a.y,a.mu)
    if a.output:open(a.output,'w').write(json.dumps(r,indent=2)+'\n')
    print(json.dumps(r,indent=2))

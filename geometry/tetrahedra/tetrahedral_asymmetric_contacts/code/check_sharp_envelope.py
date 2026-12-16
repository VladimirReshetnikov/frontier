#!/usr/bin/env python3
"""Exact interval certificate retaining the lower-endpoint variance coefficient.

Proof domain: beta>0, p_j>0, sum p_j=3+g, 0<=g<=E and
  (1+beta*(3+g)/3)^3 prod(p_j) >= prod(1+beta*p_j).
Conclusion: prod(p_j-d) >= A-b*max(g-(e-d),0).

All acceptance uses rational arithmetic. The function wc retains C(m_lo)
where earlier reports replaced C everywhere by C(1).
"""
from fractions import Fraction as F
from math import comb, isqrt
from pathlib import Path
import json

def padd(a,b):
    c=[F(0)]*max(len(a),len(b))
    for i,x in enumerate(a):c[i]+=x
    for i,x in enumerate(b):c[i]+=x
    while len(c)>1 and not c[-1]:c.pop()
    return c

def scale(a,x):return [v*x for v in a]
def mul(a,b):
    c=[F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):c[i+j]+=x*y
    return c

def power(a,n):
    p=[F(1)]
    for _ in range(n):p=mul(p,a)
    return p

def bernstein(p,lo,hi):
    n=len(p)-1;w=hi-lo
    t=[sum((p[j]*comb(j,i)*lo**(j-i)*w**i for j in range(i,n+1)),F(0)) for i in range(n+1)]
    return [sum((t[j]*F(comb(i,j),comb(n,j)) for j in range(i+1)),F(0)) for i in range(n+1)]

def ceil_frac(x,den=10**12):return F(-(-x.numerator*den//x.denominator),den)
def sqrt_ceil(x,den=10**12):
    assert x>=0
    n=isqrt(x.numerator*den*den//x.denominator)
    r=F(n,den)
    if r*r<x:r+=F(1,den)
    assert r*r>=x
    if r>0: assert (r-F(1,den))**2<x
    return r

def variance_coefficient(beta,m):
    return (1+beta*m)**3*m-beta**2*(1+beta*m)

def wc(beta,mhi,h,mlo=F(1)):
    assert 1<=mlo<=mhi and h>=0
    am=(1+beta*mhi)**3
    c=variance_coefficient(beta,mlo)
    den=3*(c-(am-beta**3)*h/3)
    assert den>0
    return 2*am*(mhi*mhi+mhi+1)/den

def local_variance(beta,W0,lo,hi,iterations=8):
    assert 0<=lo<=hi
    W=W0;mhi=1+hi/3;mlo=1+lo/3;steps=[]
    for _ in range(iterations):
        H=sqrt_ceil(F(2,3)*W*hi)
        nxt=ceil_frac(wc(beta,mhi,H,mlo))
        steps.append([str(W),str(H),str(nxt)])
        W=min(W,nxt)
    return W,steps

def verify(params,output=None):
    beta,E,W0,e,d,A,b,ell,u=(F(params[k]) for k in ['beta','E','W0','e','d','A','b','ell','u'])
    q=e-d
    assert beta>0 and 0<q<E and 0<d<e<=E
    assert d<ell<1<1+E/3<u<3+E
    assert A>0 and b>0
    def ratio(p):
        other=(3+E-p)/2
        return (1+beta*(1+E/3))**3*p*other**2/((1+beta*p)*(1+beta*other)**2)
    assert ratio(ell)<1 and ratio(u)<1
    assert W0>=wc(beta,1+E/3,u-1)
    denmax=(1+beta*(1+E/3))**3-beta**3
    assert denmax>0 and beta*beta-d*denmax>0
    records=[]; minimum=None;maxdepth=0
    def cell(lo,hi,kind,depth):
        nonlocal minimum,maxdepth
        assert lo<hi
        W,steps=local_variance(beta,W0,lo,hi)
        s=[F(3),F(1)]
        den=padd(power(padd([F(1)],scale(s,beta/3)),3),[-beta**3])
        p2=padd(scale(mul(s,s),F(1,3)),[F(0),-W/2])
        line=[A] if kind=='constant' else [A+b*q,-b]
        x=padd(scale(s,d*d),[-d**3])
        x=padd(x,scale(p2,-d));x=padd(x,scale(line,F(-1)))
        poly=padd(padd([F(1)],scale(s,beta)),scale(p2,beta*beta))
        poly=padd(poly,mul(den,x))
        coeff=bernstein(poly,lo,hi)
        if min(coeff)<0:
            assert depth<24, ('unproved',str(lo),str(hi),min(map(float,coeff)))
            assert len(records)<20000, ('certificate too large',len(records))
            mid=(lo+hi)/2
            cell(lo,mid,kind,depth+1);cell(mid,hi,kind,depth+1)
            return
        margin=min(coeff)
        minimum=margin if minimum is None else min(minimum,margin)
        maxdepth=max(maxdepth,depth)
        records.append({'lo':str(lo),'hi':str(hi),'kind':kind,'W':str(W),'bootstrap':steps,'bernstein':[str(x) for x in coeff]})
    cell(F(0),q,'constant',0)
    cell(q,E,'linear',0)
    assert records[0]['lo']=='0' and F(records[-1]['hi'])==E
    for a,c in zip(records,records[1:]):assert a['hi']==c['lo']
    result={'params':{k:str(v) for k,v in params.items()},'q':str(q),'method':'lower-endpoint variance coefficient; eight rational bootstrap steps','cells':records,'leaf_count':len(records),'max_depth':maxdepth,'minimum_bernstein_coefficient':str(minimum),'minimum_display':float(minimum),'status':'PASS'}
    if output:
        Path(output).write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k!='cells'},indent=2))
    return result

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('params');p.add_argument('--output')
    a=p.parse_args()
    verify(json.loads(Path(a.params).read_text()),a.output)

"""Prove a tilted shifted-product lower envelope by exact Bernstein coefficients.
All proof parameters are rational; every acceptance uses Fraction.
"""
from fractions import Fraction as F
from math import comb, isqrt
import json

def padd(a,b):
    c=[F(0)]*max(len(a),len(b))
    for i,x in enumerate(a):c[i]+=x
    for i,x in enumerate(b):c[i]+=x
    while len(c)>1 and c[-1]==0:c.pop()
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

def ceil_frac(x,den=10**9):return F(-(-x.numerator*den//x.denominator),den)
def sqrt_ceil(x,den=10**9):
    n=isqrt(x.numerator*den*den//x.denominator)
    r=F(n,den)
    if r*r<x:r+=F(1,den)
    assert r*r>=x
    if r>0: assert (r-F(1,den))**2<x
    else: assert x==0
    return r

def wc(beta,m,h):
    am=(1+beta*m)**3
    den=3*((1+beta)*(1+2*beta)-(am-beta**3)*h/3)
    assert den>0
    return 2*am*(m*m+m+1)/den

def local_variance(beta,W0,G):
    W=W0;m=1+G/3;steps=[]
    for _ in range(4):
        H=sqrt_ceil(F(2,3)*W*G)
        nxt=ceil_frac(wc(beta,m,H))
        steps.append([str(W),str(H),str(nxt)])
        W=min(W,nxt)
    return W,steps

def verify(params,output=None):
    beta,E,W0,e,d,A,b=(F(params[k]) for k in ['beta','E','W0','e','d','A','b'])
    q=e-d
    assert 0<q<E and 0<d<e<=E
    denmax=(1+beta*(1+E/3))**3-beta**3
    assert denmax>0 and beta*beta-d*denmax>0
    records=[]; minimum=None;maxdepth=0
    def cell(lo,hi,kind,depth):
        nonlocal minimum,maxdepth
        assert lo<hi
        W,steps=local_variance(beta,W0,hi)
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
            assert depth<22, ('unproved',str(lo),str(hi),min(map(float,coeff)))
            mid=(lo+hi)/2
            cell(lo,mid,kind,depth+1);cell(mid,hi,kind,depth+1)
            return
        margin=min(coeff)
        minimum=margin if minimum is None else min(minimum,margin)
        maxdepth=max(maxdepth,depth)
        records.append({'lo':str(lo),'hi':str(hi),'kind':kind,'W':str(W),'bootstrap':steps,'bernstein':[str(x) for x in coeff]})
    # Independent intervals meet at q; adaptive subdivision yields a finite exact cover.
    cell(F(0),q,'constant',0)
    cell(q,E,'linear',0)
    assert records[0]['lo']=='0' and F(records[-1]['hi'])==E
    for a,c in zip(records,records[1:]):assert a['hi']==c['lo']
    result={'params':{k:str(v) for k,v in params.items()},'q':str(q),'cells':records,'leaf_count':len(records),'max_depth':maxdepth,'minimum_bernstein_coefficient':str(minimum),'minimum_display':float(minimum),'status':'PASS'}
    if output:
        with open(output,'w') as f:json.dump(result,f,indent=2)
    print(json.dumps({k:v for k,v in result.items() if k!='cells'},indent=2))
    return result

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('params');p.add_argument('--output')
    a=p.parse_args()
    with open(a.params) as f:params=json.load(f)
    verify(params,a.output)

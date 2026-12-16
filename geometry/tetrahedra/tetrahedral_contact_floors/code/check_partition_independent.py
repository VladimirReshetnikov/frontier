#!/usr/bin/env python3
"""Independent exact reconstruction of depth-partition diagonal certificates.

Does not import the primary implementation or its numerical discovery code.
The proof uses convexity plus log(x)>=1-1/x; all acceptance arithmetic here
is rational. The caller supplies the certificate JSON to replay.
"""
from fractions import Fraction
from pathlib import Path
from math import prod
import argparse,json
F=Fraction

def require(v,s):
    if not v:raise ValueError(s)


def ratio(beta,S,t):
    z=S-t
    return (3+beta*S)**3*t*z*z/((1+beta*t)*(2+beta*z)**2*27)


def inspect_dual(c,beta,e):
    b,E,M,rho,d,l,u,mu,nu=[F(c[k]) for k in ['beta','e','M','rho','d','ell','upper','mu','nu']]
    require(b==beta and E==e,'shared parameters')
    L=3+e;t=list(map(F,c['t']));w=list(map(F,c['weights']))
    require(w==[M,L-M-rho,rho],'weights')
    require(beta>0 and 0<d<e,'tilt and diagonal range')
    require(0<M<3 and rho>=0 and min(w)>=0,'weight positivity')
    require(0<l<L/3<u<L,'coordinate barriers order')
    require(ratio(beta,L,l)<1 and ratio(beta,L,u)<1,'coordinate barrier proof')
    require(min(t)>0 and mu>0 and nu>0,'dual parameter positivity')
    slopes=[1-mu*w[j]/t[j]**2-nu/(t[j]+beta*t[j]**2) for j in range(3)]
    eta=sum(min(s*(l-v),s*(u-v)) for s,v in zip(slopes,t))
    cstar=1+beta*(L-d)/3
    monotonic=1-mu/l+nu*beta/cstar
    require(monotonic>0,'dual monotonicity in L')
    T=prod(1/tj+beta for tj in t)/cstar**3
    require(T>0,'positive logarithm argument')
    C=sum(t)+mu*sum(wj/tj for wj,tj in zip(w,t))+eta-L+d-mu*(3-beta*d)
    margin=C+nu*(T-1)/T
    require(margin>0,'strict rational contradiction')
    # Also check stored diagnostics, which are not premises of acceptance.
    for key,value in [('T',T),('C',C),('correction',eta),('margin',margin),('monotonicity',monotonic)]:
        require(F(c[key])==value,'stored '+key)
    require(list(map(F,c['errors']))==slopes,'stored tangent errors')
    return d,margin


def verify(data):
    beta,e,theta=map(F,(data['beta'],data['e'],data['theta']))
    require(1<theta<2 and e>0,'global domain')
    Dmax=2+e
    dg,mg=inspect_dual(data['global_diagonal'],beta,e)
    require(F(data['global_diagonal']['M'])**2>=3*theta,'global cap dominance')
    require(F(data['global_diagonal']['rho'])==0,'global floor')
    cells=data['cells'];require(len(cells)>0,'nonempty partition')
    previous=F(cells[0]['lo']);require(0<=previous<=F(1,2),'left endpoint')
    margins=[mg];records=[]
    for i,cell in enumerate(cells):
        lo,hi=F(cell['lo']),F(cell['hi'])
        require(lo==previous and lo<hi,'closed partition coverage')
        previous=hi
        da,ma=inspect_dual(cell['all'],beta,e);ds,ms=inspect_dual(cell['special'],beta,e)
        require(F(cell['all']['M'])>=min(1+hi,F(data['global_diagonal']['M'])) and 0<=F(cell['all']['rho'])<=max(F(0),3+e-2*hi-theta),'all-row cap and floor')
        # Independent maximization of the unimodal cap at interval endpoints
        # and at its sole turnover, Dmax/2, if it belongs to this interval.
        candidates=[lo,hi]
        if lo<=Dmax/2<=hi:candidates.append(Dmax/2)
        upper=max(min(a,Dmax-a)+min(F(1),theta/(1+a)) for a in candidates)
        require(F(cell['special']['M'])>=upper,'special cap maximum')
        # Minimum of max(a,Dmax-2a) occurs at Dmax/3 or an endpoint.
        candidates=[lo,hi]
        if lo<=Dmax/3<=hi:candidates.append(Dmax/3)
        lower_pair=min(max(a,Dmax-2*a)+1-theta for a in candidates)
        lower_corner=1+lo-2*min(F(1),theta/(1+lo))+max(F(0),Dmax-3*hi)
        lower=max(F(0),lower_pair,lower_corner)
        require(0<=F(cell['special']['rho'])<=lower,'special floor minimum')
        delta_all=max(F(0),dg-da);delta_special=max(delta_all,dg-ds)
        require(F(cell['delta_all'])==delta_all and F(cell['delta_special'])==delta_special,'deficit lower bounds')
        margins += [ma,ms]
        records.append(dict(index=i,lo=str(lo),hi=str(hi),d_all=str(da),d_special=str(ds),
                            delta_all=str(delta_all),delta_special=str(delta_special)))
    require((1+previous)**2>=3*theta,'right endpoint covers elementary depth cap')
    return dict(status='PASS',scope='Independent rational check of cap geometry, coverage, and convex duals',
                cells=len(cells),duals=len(margins),minimum_dual_margin=str(min(margins)),records=records)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('certificate');p.add_argument('--output');args=p.parse_args()
    out=verify(json.loads(Path(args.certificate).read_text()))
    if args.output:Path(args.output).write_text(json.dumps(out,indent=2)+'\n')
    print(out['status'],'cells',out['cells'],'duals',out['duals'],'min margin',float(F(out['minimum_dual_margin'])))

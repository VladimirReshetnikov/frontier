#!/usr/bin/env python3
"""Exact rational certificates for a partition by the largest original depth.

Verification uses only Python's standard library. The optional generation
script uses scipy solely to discover rational tangent parameters.
"""
from fractions import Fraction as F
from math import prod


def need(condition, label):
    if not condition:
        raise ValueError(label)


def barrier(beta, excess, v):
    s=3+excess
    y=(s-v)/2
    return (1+beta*s/3)**3*v*y*y/((1+beta*v)*(1+beta*y)**2)


def special_caps(theta,e,lo,hi):
    """Fixed upper cap and Lstar endpoint of a valid moving lower floor."""
    D=2+e
    a=max(lo,min(hi,D/2))
    M=min(a,D-a)+min(F(1),theta/(1+a))
    a=max(lo,min(hi,D/3))
    pair=max(a,D-2*a)+1-theta
    one_contact=1+lo-2*min(F(1),theta/(1+lo))+max(F(0),D-3*hi)
    rho=max(F(0),pair,one_contact)
    return M,rho


def dual_certificate(beta,e,M,rho,d,t,ell=F(1,2),upper=F(2)):
    """Build and verify an exact rational convex-dual certificate."""
    beta,e,M,rho,d=map(F,(beta,e,M,rho,d));t=list(map(F,t))
    L=3+e;w=[M,L-M-rho,rho]
    a=[wj/tj**2 for wj,tj in zip(w,t)]
    b=[1/(tj*(1+beta*tj)) for tj in t]
    determinant=a[0]*b[2]-a[2]*b[0]
    need(determinant>0,'positive dual determinant')
    mu=(b[2]-b[0])/determinant
    nu=(a[0]-a[2])/determinant
    errors=[1-mu*aj-nu*bj for aj,bj in zip(a,b)]
    correction=sum(err*((ell if err>=0 else upper)-tj) for err,tj in zip(errors,t))
    denominator=(1+beta*(L-d)/3)
    T=prod((1+beta*tj)/tj for tj in t)/denominator**3
    C=sum(t)+mu*sum(wj/tj for wj,tj in zip(w,t))+correction-(L-d)-mu*(3-beta*d)
    margin=C+nu*(1-1/T)
    monotonic=1-mu/ell+nu*beta/denominator
    conditions={
      'positive_tilt':beta>0,
      'positive_diagonal':0<d<e,
      'contact_cap_range':0<M<3,
      'floor_nonnegative':rho>=0,
      'weights_sum':sum(w)==L,
      'nonnegative_weights':min(w)>=0,
      'barrier_order':0<ell<L/3<upper<L,
      'lower_barrier':barrier(beta,e,ell)<1,
      'upper_barrier':barrier(beta,e,upper)<1,
      'positive_tangent_points':min(t)>0,
      'positive_multipliers':mu>0 and nu>0,
      'positive_monotonicity':monotonic>0,
      'positive_T':T>0,
      'positive_dual_margin':margin>0,
    }
    for k,v in conditions.items():need(v,k)
    return dict(beta=beta,e=e,M=M,rho=rho,d=d,t=t,ell=ell,upper=upper,
                weights=w,mu=mu,nu=nu,errors=errors,correction=correction,
                T=T,C=C,margin=margin,monotonicity=monotonic,checks=conditions)


def stringify(o):
    if isinstance(o,F):return str(o)
    if isinstance(o,dict):return {k:stringify(v) for k,v in o.items()}
    if isinstance(o,list):return [stringify(v) for v in o]
    return o


def replay_dual(data):
    c=dual_certificate(*[F(data[k]) for k in ['beta','e','M','rho','d']],
                       list(map(F,data['t'])),F(data['ell']),F(data['upper']))
    need(stringify(c)==data,'stored certificate exact reconstruction')
    return c


def verify_package(data):
    beta,e,theta,d=map(F,(data['beta'],data['e'],data['theta'],data['global_diagonal']['d']))
    need(F(1)<theta<F(2),'theta range')
    global_dual=replay_dual(data['global_diagonal'])
    need(global_dual['beta']==beta and global_dual['e']==e,'global parameters')
    need(global_dual['M']**2>=3*theta,'global cap')
    need(global_dual['rho']==0,'global floor')
    cells=data['cells'];need(len(cells)>0,'nonempty depth cover')
    left=F(cells[0]['lo']);right=F(cells[-1]['hi'])
    need(0<=left<=F(1,2),'depth cover starts below actual depth')
    need((1+right)**2>=3*theta,'depth cover reaches maximal depth')
    next_left=left
    for cell in cells:
        lo,hi=F(cell['lo']),F(cell['hi'])
        need(lo==next_left and lo<hi,'contiguous closed cover')
        next_left=hi
        ca,cs=replay_dual(cell['all']),replay_dual(cell['special'])
        need(ca['beta']==cs['beta']==beta and ca['e']==cs['e']==e,'row parameters')
        need(ca['M']>=min(1+hi,global_dual['M']) and 0<=ca['rho']<=max(F(0),3+e-2*hi-theta),'all-row depth cap and floor')
        M,rho=special_caps(theta,e,lo,hi)
        need(cs['M']>=M and 0<=cs['rho']<=rho,'special cap and floor')
        dl=max(F(0),d-ca['d']);ds=max(dl,d-cs['d'])
        need(F(cell['delta_all'])==dl and F(cell['delta_special'])==ds,'deficit conversion')
    return dict(status='PASS',cells=len(cells),duals=1+2*len(cells),theta=str(theta),e=str(e))

if __name__=='__main__':
    import json,sys
    from pathlib import Path
    print(verify_package(json.loads(Path(sys.argv[1]).read_text())))

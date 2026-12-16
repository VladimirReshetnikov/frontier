#!/usr/bin/env python3
"""Exact convex dual for a tilted-support diagonal.
All acceptance tests use rational arithmetic. No numerical optimizer is required.
"""
from fractions import Fraction as F
import math

def envelope(beta,e,t):
    L=3+e;m=L/3;y=(L-t)/2
    return (1+beta*m)**3*t*y*y/((1+beta*t)*(1+beta*y)**2)

def exact_certificate(beta,e,M,d,p0,ell=F(1,2),u=F(2),weights=None):
    beta,e,M,d=map(F,(beta,e,M,d));p0=list(map(F,p0));L=3+e
    w=[M,L-M,F(0)] if weights is None else list(map(F,weights))
    a1=w[0]/p0[0]**2;b1=1/(p0[0]*(1+beta*p0[0]))
    a3=w[2]/p0[2]**2;b3=1/(p0[2]*(1+beta*p0[2]))
    det=a1*b3-a3*b1
    mu=(b3-b1)/det;nu=(a1-a3)/det
    eps=[1-mu*wj/pj**2-nu/(pj*(1+beta*pj)) for wj,pj in zip(w,p0)]
    correction=sum(ej*((ell if ej>=0 else u)-pj) for ej,pj in zip(eps,p0))
    c=1+beta*(L-d)/3
    T=math.prod((1+beta*pj)/pj for pj in p0)/c**3
    C=sum(p0)+mu*sum(wj/pj for wj,pj in zip(w,p0))+correction-(L-d)-mu*(3-beta*d)
    margin=C+nu*(1-1/T)
    checks={
        'beta_positive':beta>0,'d_positive':d>0,'d_below_e':d<e,
        'cap_above_half_L':2*M>L,'cap_below_three':M<3,
        'ell_positive':ell>0,'ell_below_mean':ell<L/3,
        'upper_above_mean':u>L/3,'upper_below_L':u<L,
        'low_barrier':envelope(beta,e,ell)<1,
        'high_barrier':envelope(beta,e,u)<1,
        'nu_positive':nu>0,'mu_positive':mu>0,'mu_below_ell':mu<ell,
        'dual_determinant_positive':det>0,'weights_sum':sum(w)==L,'weights_nonnegative':min(w)>=0,'strict_margin':margin>0,
    }
    return dict(beta=beta,e=e,M=M,weights=w,d=d,p0=p0,ell=ell,u=u,nu=nu,mu=mu,
                eps=eps,correction=correction,T=T,C=C,margin=margin,checks=checks)

def serial(c):
    if isinstance(c,F):return {'rational':str(c),'decimal':format(float(c),'.17g')}
    if isinstance(c,dict):return {k:serial(v) for k,v in c.items()}
    if isinstance(c,list):return [serial(v) for v in c]
    return c


#!/usr/bin/env python3
"""Exact uniform and distinguished tilted-diagonal certificates.

The full-product convex dual and greatest-depth contact bounds are adapted
from the supplied Asymmetric Tilted Contacts report, Sections 8 and 9.
This checker specializes those proved lemmas to the new threshold. All
acceptance decisions use integers and fractions.Fraction. No optimizer or
transcendental evaluation is needed.
"""
from fractions import Fraction as F
from pathlib import Path
import argparse
import json


def encode(value):
    if isinstance(value,F):
        return str(value)
    if isinstance(value,dict):
        return {k:encode(v) for k,v in value.items()}
    if isinstance(value,(list,tuple)):
        return [encode(v) for v in value]
    return value


def barrier(beta,L,t):
    y=(L-t)/2
    return (1+beta*L/3)**3*t*y*y/((1+beta*t)*(1+beta*y)**2)


def convex_certificate(beta,e,d,weights,reference,ell,u):
    L=3+e
    omega=list(map(F,weights))
    t=list(map(F,reference))
    assert beta>0 and 0<d<e and 0<ell<u
    assert len(omega)==3 and len(t)==3
    assert min(omega)>=0 and sum(omega)==L and min(t)>0
    a=[wj/tj**2 for wj,tj in zip(omega,t)]
    b=[1/(tj*(1+beta*tj)) for tj in t]
    determinant=a[0]*b[2]-a[2]*b[0]
    assert determinant>0
    mu=(b[2]-b[0])/determinant
    nu=(a[0]-a[2])/determinant
    assert 0<mu<ell and nu>0
    errors=[1-mu*aj-nu*bj for aj,bj in zip(a,b)]
    assert errors[0]==0 and errors[2]==0
    correction=sum(err*((ell if err>=0 else u)-tj)
                   for err,tj in zip(errors,t))
    product=F(1)
    for tj in t:
        product*=(1+beta*tj)/tj
    ratio=product/(1+beta*(L-d)/3)**3
    assert ratio>0
    constant=(sum(t)+mu*sum(wj/tj for wj,tj in zip(omega,t))
              +correction-(L-d)-mu*(3-beta*d))
    margin=constant+nu*(1-1/ratio)
    assert margin>0
    return dict(status='PASS',diagonal_bound=d,weights=omega,reference=t,
                reference_sum=sum(t),determinant=determinant,mu=mu,nu=nu,
                tangent_errors=errors,box_correction=correction,
                ratio=ratio,constant=constant,margin=margin)


def verify(params):
    keys=['theta','beta','e','d','d0','M','Mstar','ell','u']
    theta,beta,e,d,d0,M,Mstar,ell,u=(F(params[k]) for k in keys)
    assert 1<theta<F(5,3) and beta>0 and 0<d0<d<e
    L=3+e
    assert 0<ell<L/3<u<L
    mlow=F(5,3)-theta
    mhigh=(5+e)/3-theta
    exact_special_cap=1+e/2+theta/(2+e/2)
    margins={
        'common_contact_cap':M*M-3*theta,
        'common_cap_below_minimum_sum':3-M,
        'common_twice_cap_above_maximum_sum':2*M-L,
        'positive_distinguished_lower_cap':mlow,
        'special_upper_cap_rounding':Mstar-exact_special_cap,
        'special_middle_lower_feasibility':3-Mstar-2*mlow,
        'special_middle_upper_feasibility':2*Mstar-L+mhigh,
        'lower_coordinate_barrier':1-barrier(beta,L,ell),
        'upper_coordinate_barrier':1-barrier(beta,L,u),
        'forced_diagonal_improvement':d-d0,
    }
    for name,value in margins.items():
        if name=='special_upper_cap_rounding':
            assert value>=0,(name,value)
        else:
            assert value>0,(name,value)
    uniform_weights=[M,L-M,F(0)]
    special_weights=[Mstar,L-Mstar-mhigh,mhigh]
    uniform=convex_certificate(beta,e,d,uniform_weights,
                              params['uniform_reference'],ell,u)
    special=convex_certificate(beta,e,d0,special_weights,
                              params['distinguished_reference'],ell,u)
    if 'margin_floors' in params:
        for name,record in [('uniform',uniform),('distinguished',special)]:
            floor=F(params['margin_floors'][name])
            assert floor>=0 and record['margin']>floor
    result=dict(status='PASS',parameters=params,maximum_sum=L,
                special_lower_caps=[mlow,mhigh],
                exact_special_upper_cap=exact_special_cap,
                geometric_margins=margins,
                certificates=dict(uniform=uniform,distinguished=special),
                scope='Uniform d_i<=d and distinguished d_0<=d0, conditional on the tilted-support and greatest-depth contact lemmas. No finite contact traversal is performed.')
    return encode(result)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('parameters',type=Path)
    parser.add_argument('--output',type=Path)
    args=parser.parse_args()
    result=verify(json.loads(args.parameters.read_text()))
    if args.output:
        args.output.write_text(json.dumps(result,indent=2)+'\n')
    from decimal import Decimal,localcontext
    with localcontext() as ctx:
        ctx.prec=30
        for name,record in result['certificates'].items():
            margin=F(record['margin'])
            display=Decimal(margin.numerator)/Decimal(margin.denominator)
            print(name,'PASS; exact margin > 0; display',display)
    print('BOTH DIAGONAL CERTIFICATES PASSED')

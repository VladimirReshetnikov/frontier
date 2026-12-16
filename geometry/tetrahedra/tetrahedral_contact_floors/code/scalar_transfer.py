#!/usr/bin/env python3
"""Exact transfer from a new analytic depth cut to the supplied finite theorem."""
from fractions import Fraction as F
from decimal import Decimal, localcontext
from math import isqrt
from pathlib import Path
import argparse
import json

ROOT = Path(__file__).resolve().parents[1]
OLD_THETA = F(40694834,24796875)


def ceil_cube_root(value):
    lo,hi=0,1
    while hi**3*value.denominator<value.numerator:
        hi*=2
    while lo+1<hi:
        mid=(lo+hi)//2
        if mid**3*value.denominator>=value.numerator:
            hi=mid
        else:
            lo=mid
    return hi


def verify(e,theta):
    e,theta=F(e),F(theta)
    theta0,D0=F(41,25),F(529,256)
    Gamma=2+e
    kappa=D0/Gamma
    assert theta==F(2,3)+(Gamma/D0)*(theta0-F(2,3))
    assert OLD_THETA<theta<2 and 1<theta0<theta
    R0=F(ceil_cube_root(27*theta0*10**12),10**4)
    Rhat0=F(-(-(R0*2**20).numerator//(R0*2**20).denominator),2**20)
    C0=F(-(-(10**6*(R0-1-D0)).numerator//(10**6*(R0-1-D0)).denominator),10**6)
    R=F(ceil_cube_root(27*theta*10**18),10**6)
    v=16*theta*10**12
    gs=isqrt(v.numerator//v.denominator)
    if gs**2<v:
        gs+=1
    G=F(gs,10**6)-3
    corner=kappa*R+(1-kappa)*G
    defect=kappa**2*(R-1)+D0*(1-2*kappa)
    margins={
        'authorized_depth':Gamma-D0,
        'R_cube':R**3-27*theta,
        'G_square':(G+3)**2-16*theta,
        'R_above_G':R-G,
        'paired_excursion':theta0-(F(2,3)+kappa*(theta-F(2,3))),
        'row_cap':theta0-theta*(1+2*kappa)/3,
        'corner_budget':27*theta0-corner**3,
        'defect_budget':R0-1-D0-defect,
    }
    assert margins['paired_excursion']==0
    assert all(v>0 for k,v in margins.items() if k!='paired_excursion')
    assert R0==F(35379,10000) and Rhat0==F(1854879,524288)
    assert C0==F(235747,500000)
    cube=F(729)/theta
    with localcontext() as ctx:
        ctx.prec=80
        dec=lambda q:Decimal(q.numerator)/Decimal(q.denominator)
        endpoint=dec(cube)**(Decimal(1)/3)
        old=dec(F(729)/OLD_THETA)**(Decimal(1)/3)
        lo=F(int(endpoint*10**15),10**15)
        hi=lo+F(1,10**15)
        display={
            'new_upper':str(endpoint),
            'latest_input_upper':str(old),
            'decrease':str(old-endpoint),
            'interval_width_reduction_percent':str(100*(old-endpoint)/(old-Decimal('4.5'))),
        }
    assert lo**3<cube<hi**3
    parameters=dict(e=e,theta=theta,theta0=theta0,D0=D0,Gamma=Gamma,kappa=kappa,
                    R0=R0,Rhat0=Rhat0,tau0=Rhat0**3/27,C0=C0,R=R,G=G,
                    corner_budget=corner,defect_budget=defect,upper_cube=cube)
    return {'status':'PASS','parameters':{k:str(v) for k,v in parameters.items()},
            'margins':{k:str(v) for k,v in margins.items()},
            'certified_endpoint_interval':[str(lo),str(hi)],'display':display,
            'strictness':'The pair scalar margin is zero. Actual contraction is strictly smaller because original depth is strictly greater than Gamma.'}


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run without -O: assertions are acceptance checks.')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('certificate',type=Path)
    parser.add_argument('--output',type=Path)
    args=parser.parse_args()
    data=json.loads(args.certificate.read_text())
    result=verify(data['e'],data['theta'])
    rendered=json.dumps(result,indent=2)+'\n'
    if args.output:
        args.output.write_text(rendered)
    print(rendered)

#!/usr/bin/env python3
"""Independent integer-root and exact inequality audit of the final transfer."""
from fractions import Fraction as Q
from pathlib import Path
import argparse,json


def root_above(q,n,scale):
    a,b=0,scale
    while Q(b,scale)**n<q:
        b*=2
    while b-a>1:
        c=(a+b)//2
        if Q(c,scale)**n<q:
            a=c
        else:
            b=c
    r=Q(b,scale)
    assert (r-Q(1,scale))**n<q<=r**n
    return r


def verify(e,t):
    e,t=Q(e),Q(t)
    g=2+e; D=Q(529,256); b=Q(41,25); k=D/g
    expected=(Q(2,3)*D+g*(b-Q(2,3)))/D
    assert t==expected and Q(40694834,24796875)<t<2
    r=root_above(27*t,3,10**6)
    h=root_above(16*t,2,10**6)-3
    r0=root_above(27*b,3,10**4)
    corner=k*r+(1-k)*h
    defect=k*k*(r-1)+D*(1-2*k)
    checks={
        'authorized_depth':g-D,
        'R_cube':r*r*r-27*t,
        'G_square':(h+3)**2-16*t,
        'R_above_G':r-h,
        'paired_excursion':b-Q(2,3)-k*(t-Q(2,3)),
        'row_cap':b-t*(1+2*k)/3,
        'corner_budget':27*b-corner**3,
        'defect_budget':r0-1-D-defect,
    }
    assert 0<k<1 and checks['paired_excursion']==0
    assert all(v>0 for name,v in checks.items() if name!='paired_excursion')
    cube=Q(729)/t
    hi=root_above(cube,3,10**15)
    lo=hi-Q(1,10**15)
    assert lo**3<cube<hi**3
    return {'status':'PASS','parameters':{n:str(v) for n,v in
            dict(e=e,theta=t,theta0=b,D0=D,Gamma=g,kappa=k,R0=r0,R=r,G=h,upper_cube=cube).items()},
            'margins':{n:str(v) for n,v in checks.items()},
            'certified_endpoint_interval':[str(lo),str(hi)]}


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

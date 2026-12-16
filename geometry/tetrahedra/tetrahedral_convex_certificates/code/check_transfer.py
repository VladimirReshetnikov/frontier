#!/usr/bin/env python3
"""Exact reflected-hull transfer for the combined analytic certificate.

All proof decisions use fractions/integers. Decimal values are display only.
This checker does not execute or establish the finite contact theorem.
"""
from fractions import Fraction as F
from decimal import Decimal,localcontext
from pathlib import Path
import argparse,json


def ceil_root(target,degree,scale,lower,upper):
    assert F(lower,scale)**degree<target<=F(upper,scale)**degree
    while upper-lower>1:
        mid=(lower+upper)//2
        if F(mid,scale)**degree>=target:upper=mid
        else:lower=mid
    value=F(upper,scale)
    assert value**degree>=target>(value-F(1,scale))**degree
    return value


def ceil_fraction(value,scale):
    answer=F(-(-value.numerator*scale//value.denominator),scale)
    assert answer>=value>answer-F(1,scale)
    return answer


def verify(params):
    if not __debug__:raise RuntimeError('Python assertions must remain enabled.')
    p={k:F(v) for k,v in params['analytic'].items()}
    finite={k:F(v) for k,v in params['finite_base'].items()}
    theta,e,d,d0=(p[k] for k in ['theta','e','d','d0'])
    theta0,D0=(finite[k] for k in ['theta0','D0'])
    assert 1<theta0<theta<F(5,3) and 0<d0<d<e
    R0=ceil_root(27*theta0,3,10**4,30000,40000)
    Rhat0=ceil_fraction(R0,2**20)
    C0=ceil_fraction(R0-1-D0,10**6)
    Gamma=2+e;kappa=D0/Gamma
    assert 0<kappa<1
    R=ceil_root(27*theta,3,10**6,3000000,4000000)
    G=ceil_root(16*theta,2,10**6,5000000,6000000)-3
    corner_budget=kappa*R+(1-kappa)*G
    defect_budget=kappa*kappa*(R-1)+D0*(1-2*kappa)
    margins={
      'original_depth_minus_finite_depth':Gamma-D0,
      'R_root_ceiling':R**3-27*theta,
      'G_root_ceiling':(G+3)**2-16*theta,
      'R_minus_G':R-G,
      'Gamma_below_R_minus_one':R-1-Gamma,
      'pair_transfer':theta0-(F(2,3)+kappa*(theta-F(2,3))),
      'row_transfer':theta0-theta*(1+2*kappa)/3,
      'corner_transfer':27*theta0-corner_budget**3,
      'defect_transfer':R0-1-D0-defect_budget,
      'actual_finite_corner_transfer':Rhat0**3-corner_budget**3,
      'actual_finite_defect_transfer':C0-defect_budget,
      'finite_corner_rounding':Rhat0**3-27*theta0,
      'finite_defect_rounding':C0-(R0-1-D0),
    }
    for name,value in margins.items():assert value>0,(name,value)
    oldtheta=F(params['comparison']['strongest_input_theta'])
    assert theta>oldtheta
    upper_cube=729/theta;old_cube=729/oldtheta
    assert upper_cube==F(12150000,27343)<old_cube
    upper_decimal=ceil_root(upper_cube,3,10**8,700000000,800000000)
    assert upper_decimal**3>upper_cube
    with localcontext() as ctx:
        ctx.prec=80
        decimal=lambda value:Decimal(value.numerator)/Decimal(value.denominator)
        new=decimal(upper_cube)**(Decimal(1)/3)
        old=decimal(old_cube)**(Decimal(1)/3)
        display={
          'upper_endpoint':str(new),
          'strongest_attached_upper_endpoint':str(old),
          'absolute_upper_reduction':str(old-new),
          'previous_interval_width':str(old-Decimal('4.5')),
          'new_interval_width':str(new-Decimal('4.5')),
          'interval_width_reduction_percent':str(100*(old-new)/(old-Decimal('4.5'))),
          'rigorous_outward_decimal_upper_endpoint':str(decimal(upper_decimal)),
        }
    variables=dict(theta=theta,theta0=theta0,D0=D0,R0=R0,Rhat0=Rhat0,C0=C0,
                   Gamma=Gamma,kappa=kappa,R=R,G=G,corner_budget=corner_budget,
                   defect_budget=defect_budget)
    return {'status':'PASS','scope':'Exact final scalar transfer only; the analytic depth authorization and complete finite contact proof are separate premises.',
            'parameters':{k:str(v) for k,v in variables.items()},
            'strict_positive_margins':{k:str(v) for k,v in margins.items()},
            'upper_endpoint_cube':str(upper_cube),
            'rigorous_endpoint_interval':[str(upper_decimal-F(1,10**8)),str(upper_decimal)],
            'display':display}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('parameters',type=Path)
    parser.add_argument('--output',type=Path)
    args=parser.parse_args()
    result=verify(json.loads(args.parameters.read_text()))
    text=json.dumps(result,indent=2)+'\n'
    if args.output:args.output.write_text(text)
    print(text,end='')

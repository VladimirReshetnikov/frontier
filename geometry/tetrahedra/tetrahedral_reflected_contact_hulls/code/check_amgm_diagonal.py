#!/usr/bin/env python3
"""Exact rational audit of a weighted-AMGM support-diagonal certificate.

No floating-point value is used in a proof decision. The optional Decimal
numbers are display values only. Python's standard library is sufficient.
"""
from fractions import Fraction as F
from decimal import Decimal, localcontext
import json

def decimal(f):
    with localcontext() as ctx:
        ctx.prec = 50
        return str(Decimal(f.numerator) / Decimal(f.denominator))

def audit():
    theta=F(81753,50000)
    e=F(16451,250000)
    d=F(32453,500000)
    M=F(443,200)
    x=F(6451,6250)
    y=F(12453,12500)
    c=1/(x*y)
    a1=c/x
    a2=c/y
    mu=F(139,5000)
    beta1=F(5965987,10**8)
    beta2=F(2374149,10**8)
    C=(1-a2)*mu
    cap=3+e+3*mu-3*c-2*beta1-2*beta2
    assert 0<e<=F(7,100) and 0<d<e
    assert 0<a1<1 and 0<a2<1
    assert a1*a2==c**3
    assert mu>0 and beta1>0 and beta2>0
    margins={
      'coordinate_cap':M*M/3-theta,
      'lower_total_vs_coordinate_cap':3-M,
      'twice_cap_vs_total_upper':2*M-(3+e),
      'monotone_diagonal_function':3-M-C,
      'first_square_root':(1-a1)*mu*M-beta1**2,
      'second_square_root':(1-a2)*mu*(3+e-M)-beta2**2,
      'rational_diagonal_rounding':d-cap,
    }
    h=e-d
    A=1-d*(3+h)**2/3+d*d*(3+h)-d**3
    margins['common_shift_gap']=2*A-theta
    assert all(v>0 for v in margins.values())
    values={'theta':theta,'e':e,'d':d,'M':M,'x':x,'y':y,'c':c,
            'a1':a1,'a2':a2,'mu':mu,'beta1':beta1,'beta2':beta2,
            'unrounded_dual_cap':cap,'common_shift_threshold':2*A}
    out={'status':'PASS','all_proof_comparisons':'exact rational arithmetic',
         'values':{k:{'fraction':str(v),'decimal':decimal(v)} for k,v in values.items()},
         'strict_margins':{k:{'fraction':str(v),'decimal':decimal(v)} for k,v in margins.items()}}
    return out

if __name__=='__main__':
    print(json.dumps(audit(),indent=2))

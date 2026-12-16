#!/usr/bin/env python3
"""Exact scalar certificate for the weighted tilted diagonal lemma.

Pass beta e d H U as rational strings; omitted arguments use the frozen parameters of the paper.
The checker contains no floating-point acceptance tests.
"""
from fractions import Fraction as F
from pathlib import Path
import json
import sys


def certificate(beta, e, d, H, U):
    q=e-d
    S=3+q
    M=S/3
    p=1+H
    y=(S-p)/2
    A=(1+beta*M)**3
    denominator=(1+beta)*(1+2*beta)-(A-beta**3)*H/3
    Wc=2*A*(M*M+M+1)/(3*denominator)
    Le=3+e
    V=U*U+(Le-U)**2-Le*Le/3
    tangent=Le*d*(1+beta*M)/(3-beta*d)
    checks={
      'positive_beta':beta,
      'positive_e':e,
      'positive_d':d,
      'positive_q':q,
      'positive_denominator':denominator,
      'positive_tangent_denominator':3-beta*d,
      'cap_below_three':3-U,
      'sum_below_twice_cap':2*U-3-e,
      'variance_decreasing':3*U/2-3-e,
      'coordinate_above_mean':H-q/3,
      'coordinate_below_sum':S-p,
      'coordinate_test':(1+beta*p)*(1+beta*y)**2-A*p*y*y,
      'variance_positive':V,
      'endpoint_monotonicity':1-q*(2*U/V+F(4,3)),
      'diagonal_certificate':tangent*tangent-V*Wc*q,
    }
    assert all(x>0 for x in checks.values()), {k:str(v) for k,v in checks.items() if v<=0}
    def rec(x):return {'exact':str(x),'decimal':float(x)}
    return {
      'status':'PASS',
      'parameters':dict(zip(['beta','e','d','H','U'],map(rec,[beta,e,d,H,U]))),
      'derived':{k:rec(x) for k,x in {'q':q,'Wc':Wc,'V':V,'tangent':tangent}.items()},
      'strict_positive_margins':{k:rec(v) for k,v in checks.items()},
    }

if __name__=='__main__':
    args=sys.argv[1:] or ['9/4','13563/200000','197/3125','459/4000','4431/2000']
    assert len(args)==5, 'Need beta e d H U'
    result=certificate(*map(F,args))
    print(json.dumps(result,indent=2))

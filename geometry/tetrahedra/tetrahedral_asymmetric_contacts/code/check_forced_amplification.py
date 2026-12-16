#!/usr/bin/env python3
"""Exact common-shift amplification with one forced diagonal improvement.

Premises: four tilted rows with diagonal d_i<=d; one specified d_0<=dstar;
the certified shifted-product envelope with A,b,e,d; ell<p_ij<u.
Geometric corner-simplex inequality is a separate premise.
"""
from fractions import Fraction as F
from decimal import Decimal,localcontext
from pathlib import Path
import json,argparse

def audit(params,theta,dstar):
    p={k:F(v) for k,v in params.items()}
    theta=F(theta);dstar=F(dstar)
    d,A,b,e,u,ell=(p[k] for k in ('d','A','b','e','u','ell'))
    eps=d-dstar;B=A-b*d;c=B/(u-d)
    product=(A-b*eps)*(A+c*eps)**3
    margins={
        'positive_special_diagonal':dstar,
        'forced_diagonal_slack':eps,
        'positive_shifted_entries':ell-d,
        'positive_uniform_row_product':B,
        'positive_two_entry_factor':c,
        'whole_cube_product_monotonicity':3*c*B-b*(A+3*c*d),
        'forced_corner_fourth_power':16*product-theta**4,
    }
    assert 0<dstar<d<e and theta>0 and b>0
    assert all(v>0 for v in margins.values()),margins
    with localcontext() as ctx:
        ctx.prec=60
        def dec(q):return Decimal(q.numerator)/Decimal(q.denominator)
        corner=2*dec(product)**(Decimal(1)/4)
        displays={'corner_lower_bound':str(corner),'target':str(dec(theta)),
            'corner_minus_target':str(corner-dec(theta))}
    return {'status':'PASS','parameters':{**{k:str(v) for k,v in p.items()},'theta':str(theta),'dstar':str(dstar),'epsilon':str(eps),'B':str(B),'c':str(c)},
        'product_lower_bound':str(product),'positive_margins':{k:str(v) for k,v in margins.items()},'display':displays}

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('params',type=Path);parser.add_argument('--theta',default='81859/50000');parser.add_argument('--dstar',default='59689623/1000000000');parser.add_argument('--output',type=Path)
    a=parser.parse_args();r=audit(json.loads(a.params.read_text()),a.theta,a.dstar)
    s=json.dumps(r,indent=2)+'\n'
    if a.output:a.output.write_text(s)
    print(s,end='')

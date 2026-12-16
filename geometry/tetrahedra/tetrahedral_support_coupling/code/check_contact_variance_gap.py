#!/usr/bin/env python3
"""Exact constants for the rational, contact-variance depth gap."""
from fractions import Fraction as F
from decimal import Decimal, getcontext
from pathlib import Path
import json
from check_strengthened_gap import quantities
getcontext().prec=40

def dec(x):
    return str(Decimal(x.numerator)/Decimal(x.denominator))

def data(x):
    return {'exact':str(x),'decimal':dec(x)}

def main():
    M=F(67,30);V0=M*M+(3-M)**2-3
    assert V0==F(1159,450)
    assert 3*F(83,50)<M*M
    min_entry_product=F(73,100)*(F(307,100)-F(73,100))**2/4
    assert min_entry_product==F(999297,1000000)<1
    variance=F(207,82)
    gamma=F(3,20)
    linear=F(307,300)*gamma*F(7,100)
    assert linear==F(2149,200000)
    margin=(1-linear)**2-V0*variance*gamma
    assert margin==F(5525746241,1640000000000)>0
    rows=[]
    for theta in [F(81,50),F(13,8),F(163,100),F(41,25),F(33,20),F(83,50)]:
        candidates=[]
        for en in range(1,int(F(7,100)*8192)+1):
            e=F(en,8192);d=e-gamma*e*e
            A,B,b,c,mono=quantities(e,d)
            if 2*A>=theta:
                candidates.append((e,d,A,B,b,c,mono))
        e,d,A,B,b,c,mono=max(candidates)
        row={k:data(v) for k,v in {
          'theta':theta,'e':e,'D_gap':2+e,'diagonal_bound_d':d,
          'A':A,'B':B,'b':b,'c':c,'authorized_threshold':2*A,
          'threshold_margin':2*A-theta,'row_product_monotonicity_margin':mono,
        }.items()}
        rows.append(row)
        print('theta='+str(theta)+' e='+str(e)+' D_gap='+str(2+e)
              +' d='+str(d)+' threshold='+dec(2*A))
    output={
      'maximum_theta':data(F(83,50)), 'maximum_e':data(F(7,100)),
      'gamma':data(gamma), 'contact_coordinate_cap':data(M),
      'contact_variance_cap':data(V0),
      'product_row_variance_multiplier':data(variance),
      'entry_lower_bound_product_check':data(min_entry_product),
      'squared_cauchy_margin':data(margin),
      'parameter_sets':rows,
      'status':'all exact comparisons passed',
    }
    (Path(__file__).resolve().parent.parent / 'verification' / 'contact_variance_gap_constants.json').write_text(json.dumps(output,indent=2)+'\n')
    print('PASS: all rational geometric and parameter checks')

if __name__=='__main__':main()

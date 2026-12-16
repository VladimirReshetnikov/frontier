#!/usr/bin/env python3
"""Exact rational parameters for the support-optimality depth-gap lemma.

All mathematical decisions use Fraction. Decimal strings are for display.
Run without arguments to regenerate strengthened_gap_constants.json.
"""
from fractions import Fraction as F
from decimal import Decimal, getcontext
from pathlib import Path
import json

E_DEN = 8192
D_DEN = 1 << 22
THETAS = [F(81, 50), F(13, 8), F(163, 100), F(41, 25), F(33, 20), F(83, 50)]
getcontext().prec = 40


def dec(x):
    return str(Decimal(x.numerator) / Decimal(x.denominator))


def radical_margin(e, d):
    p = 2 + 2*e/3 - d
    assert p > 0
    return 4 - p*p*(1 + e/3)


def least_upper_diagonal(e):
    """Smallest d on 2^-22 grid satisfying d >= f(e), exactly."""
    high = int(e*D_DEN)
    assert F(high, D_DEN) == e  # chosen e grid nests in d grid
    low = 0
    assert radical_margin(e, F(high, D_DEN)) >= 0
    while low < high:
        mid = (low+high)//2
        if radical_margin(e, F(mid,D_DEN)) >= 0:
            high = mid
        else:
            low = mid+1
    d = F(low,D_DEN)
    assert 0 < d <= e
    assert radical_margin(e,d) >= 0
    assert low == 0 or radical_margin(e,F(low-1,D_DEN)) < 0
    return d


def quantities(e,d):
    assert 0 < d <= e <= F(9,100)
    s = 3+e-d
    A = 1-d*s*s/3+d*d*s-d**3
    B = 1-d*(3+e)**2/3+d*d*(3+e)-d**3
    b = 2*d+F(2,3)*d*(e-2*d)
    c = (F(7,10)-d)**2
    assert A-b*d == B
    assert B > F(7,10)
    assert c >= F(61,100)**2
    assert 0 < b < F(1,5)
    assert A+3*c*d < F(6,5)
    monotonicity_margin = 3*c*B-b*(A+3*c*d)
    assert monotonicity_margin > 0
    return A,B,b,c,monotonicity_margin


def record(e,d,theta):
    A,B,b,c,monotonicity = quantities(e,d)
    assert 2*A >= theta
    values = {
      'theta':theta, 'e':e, 'retained_depth_D':2+e,
      'diagonal_bound_d':d, 'off_diagonal_sum_surplus_h':e-d,
      'A':A, 'B':B, 'b':b, 'c':c,
      'authorized_threshold':2*A,
      'threshold_margin':2*A-theta,
      'radical_margin':radical_margin(e,d),
      'monotonicity_margin':monotonicity,
      'old_same_e_threshold':2*(1-e)**3,
    }
    return {k:{'exact':str(v),'decimal':dec(v)} for k,v in values.items()}


def main():
    rows=[]
    # Enumerate all e-values; no monotonicity assumption about grid rounding.
    feasible=[]
    for en in range(1, int(F(9,100)*E_DEN)+1):
        e=F(en,E_DEN)
        d=least_upper_diagonal(e)
        A,*_=quantities(e,d)
        feasible.append((e,d,2*A))
    for theta in THETAS:
        e,d,th=max((e,d,th) for e,d,th in feasible if th >= theta)
        row=record(e,d,theta)
        old_e=max(F(en,E_DEN) for en in range(1,int(F(9,100)*E_DEN)+1)
                  if 2*(1-F(en,E_DEN))**3 >= theta)
        row['largest_old_e_on_grid']={'exact':str(old_e),'decimal':dec(old_e)}
        row['gain_in_e']={'exact':str(e-old_e),'decimal':dec(e-old_e)}
        rows.append(row)
        print('theta='+str(theta)+' e='+str(e)+' d='+str(d)
              +' threshold='+dec(th)+' old_e='+str(old_e))
    simple=record(F(555,8192),F(69,1024),F(81,50))
    assert simple['authorized_threshold']['exact']=='55739690569/34359738368'
    assert simple['radical_margin']['exact']=='5128111/137438953472'
    output={'e_grid_denominator':E_DEN,'d_grid_denominator':D_DEN,
            'parameter_sets':rows,'simple_same_depth_example':simple,
            'status':'all exact comparisons passed'}
    path=(Path(__file__).resolve().parent.parent / 'verification' / 'strengthened_gap_constants.json')
    path.write_text(json.dumps(output,indent=2)+'\n')
    print('PASS: exact squared-radical, chord, positivity, and threshold checks')

if __name__=='__main__':
    main()

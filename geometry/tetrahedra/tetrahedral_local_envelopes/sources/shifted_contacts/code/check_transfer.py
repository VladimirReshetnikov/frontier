#!/usr/bin/env python3
"""Exact scalar checks for the strengthened-row, centroid-margin transfer.

The finite premise is the complete 1.635 contact certificate at the
parameters below. This script verifies the new analytic transfer; it does
not substitute for the finite traversal or the geometric proofs.
No floating point value authorizes any proof decision.
"""
from fractions import Fraction as F
from decimal import Decimal, localcontext
import json

theta0 = F(327,200)
D = F(16922,8192)
R0 = F(35343,10000)
theta = F(102191,62500)
e = F(41121,625000)
R = F(3534263,1000000)
G = F(2114773,1000000)

assert F(321,5000) <= e <= F(7,100)
assert 1 < theta0 < theta <= F(4107,2500)
assert 0 < D < R0-1
assert D < 2+e

d = e-e*e/5
q = e-d
Q_factored = 2*((1-d)**3-d*(F(29,25)-d)*q)
Q = (2-6*e+F(36,5)*e**2-F(608,125)*e**3
     +F(1208,625)*e**4-F(2,5)*e**5+F(4,125)*e**6)
assert Q == Q_factored
old_Q = (2-6*e+F(36,5)*e**2-F(26,5)*e**3
         +2*e**4-F(32,75)*e**5+F(14,375)*e**6)
assert Q-old_Q == 2*e**3*(5-e)*(5*e**2+63)/1875 > 0
kappa = D/(2+e)
h = (1-kappa)/3
M = kappa*R+(1-kappa)*G
C = kappa*kappa*(R-1)+D*(1-2*kappa)
checks = {
    'depth_authorization': Q-theta,
    'effective_pair_transfer': theta0-(1+kappa*(theta-1)-h),
    'upper_cap_transfer': 2*h-(theta-theta0)/theta,
    'corner_budget_transfer': 27*theta0-M**3,
    'defect_budget_transfer': R0-1-D-C,
    'rational_R_ceiling': R**3-27*theta,
    'sharp_G_ceiling': (G+3)**2-16*theta,
    'G_less_R': R-G,
}
assert G+3 > 0
assert all(v>0 for v in checks.values())
assert 729/theta == F(45562500,102191)
values = {'theta0':theta0,'D0':D,'R0':R0,'theta':theta,'e':e,
          'd':d,'q':q,'Q':Q,'kappa':kappa,'h':h,'R':R,'G':G,
          'M':M,'C':C,**checks}
report = {
    'status':'PASS',
    'finite_premise': 'Complete theta0=327/200, D=16922/8192, R0=35343/10000 certificate',
    'gap_polynomial_coefficients': ['2','-6','36/5','-608/125','1208/625','-2/5','4/125'],
    'upper_cube': str(729/theta),
    'values': {key:{'exact':str(value),'decimal_display':float(value)}
               for key,value in values.items()},
}
with localcontext() as ctx:
    ctx.prec = 70
    upper = (Decimal(45562500)/Decimal(102191))**(Decimal(1)/Decimal(3))
    old = (Decimal(145800000)/Decimal(326001))**(Decimal(1)/Decimal(3))
    report['upper_decimal_display'] = str(upper)
    report['old_upper_decimal_display'] = str(old)
    report['endpoint_decrease_display'] = str(old-upper)
    report['interval_width_reduction_percent_display'] = str(100*(old-upper)/(old-Decimal('4.5')))
print(json.dumps(report,indent=2))

#!/usr/bin/env python3
"""Exact rational checks for the variable depth-gap proof.

No numerical optimizer is used. Decimal output is explanatory only.
The polynomial/monotonicity reasoning is given in Section7 of tetrahedral_retained_depth.tex.
"""
from fractions import Fraction as F
import json

emax=F(9,100)
t=F(7,10)
offdiag_product=t*(3+emax-t)**2/4
assert offdiag_product==F(399847,400000)<1
B_lower=1-3*emax-emax**3/3
assert B_lower>F(7,10)
upper_product=1+3*t*t*emax
assert upper_product<F(6,5)
derivative_gap=3*(t-emax)**2*F(7,10)-F(9,50)*F(6,5)
assert derivative_gap==F(56541,100000)>0

cases=[]
for e,theta in [(F(555,8192),F(81,50)), (F(587,8192),F(8,5)), (F(9,128),F(159,100)), (F(2,25),F(31,20))]:
    A=(1-e)**3
    B=1-3*e+e**2-e**3/3
    b=2*e-2*e**2/3
    c=(t-e)**2
    assert A-B==e*b
    exact_gap=3*c*B-b*(A+3*c*e)
    assert exact_gap>0
    threshold=2*A
    assert threshold>=theta
    assert e<=emax
    cases.append(dict(e=str(e),depth_sum=str(2+e),row_sum=str(3+e),
                      gap_threshold=str(threshold),gap_decimal=float(threshold),
                      candidate_theta=str(theta),derivative_gap=str(exact_gap)))

print(json.dumps(dict(status="PASS",uniform_offdiag_product=str(offdiag_product),
                     uniform_B_lower=str(B_lower),uniform_A_plus_3ce_upper=str(upper_product),
                     uniform_derivative_gap=str(derivative_gap),cases=cases),indent=2))

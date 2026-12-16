#!/usr/bin/env python3
"""Exact rational arithmetic in the elementary e=2/25 depth-gap proof."""
from fractions import Fraction as F

e=F(2,25)
t=F(7,10)
A=(1-e)**3
B=1-3*e+e**2-e**3/3
b=(A-B)/e
c=(t-e)**2
margin=3*c*B-b*(A+3*c*e)
assert (A,B,b,c,margin)==(F(12167,15625),F(35917,46875),F(292,1875),F(961,2500),F(87653983,117187500))
assert t*((3+e-t)/2)**2 == F(99127,100000) < 1
assert 0<e<t<1 and 0<B<A and margin>0
assert e-2<0
assert 2*A == F(24334,15625)
assert 2/(2+e) == F(25,26)
print({'e':str(e),'theta_depthgap':str(2*A),'normalized_factor':str(2/(2+e)),'monotonicity_margin':str(margin)})
print('ALL RATIONAL CHECKS PASSED')

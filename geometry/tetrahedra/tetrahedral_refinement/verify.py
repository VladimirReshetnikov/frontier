#!/usr/bin/env python3
"""Exact parameter certificate for the universal bound 67500/7673.

Python standard library only. This certifies the rational comparisons in the
analytic proof. It is not a formal proof of the continuous geometric lemmas.
"""
from fractions import Fraction as F

R = F(7673, 2500)
b = F(92431, 20000)
E = F(523, 5000)
G = F(489, 25000)
alpha = F(39, 500)

Cmax = F(4, 27) / ((F(2,3)-E)**2 * (F(1,3)+E))
s_opt = E / ((F(2,3)-E)*(F(1,3)+E))
H = (1-2*alpha)*b + 3 - 9*alpha + 3*alpha*R
endpoint = (F(1,3)+E-2*G)*b-(3*E-2*G)*R

def show(label, value):
    assert value > 0, (label, value)
    print(f'{label}: {value} = {float(value):.16g} > 0')

assert 3 < R < b < 6
assert 0 < alpha < F(1,3)
assert 0 < E < F(1,6)
assert 0 < G < E/2
assert 0 < s_opt < 1
assert H > 0
assert G+F(2,3)-E > 0
assert F(1,3)+E-2*G > 0

show('Tilted-star certificate', 432*(1-3*alpha)-H**3)
show('Optimized finite-tilt certificate', Cmax-(R/3)**3)
show('Upper bound for gamma(E), after squaring',
     9*(1+3*E)*(G+F(2,3)-E)**2-4)
show('Endpoint mixed-volume certificate', endpoint-1)
show('Contact parameter range R^3 < 32', 32-R**3)
show('Derivative range R^4 < 108', 108-R**4)
show('Gamma < E/2', E/2-G)
show('Positive mixed-volume coefficient', F(1,3)+E-2*G)

# Polynomial identity used to prove gamma(e) <= e/2 for 0 <= e <= 1/6.
# All coefficients in expansion of (1+3e)(4-3e)^2-16 are exact.
assert (1+3*E)*(4-3*E)**2-16 == 3*E*(8-21*E+9*E**2)
assert 8-21*F(1,6) > 0

upper=F(27)/R
previous=F(90000,10097)
other=F(112499,12500)
assert upper==F(67500,7673)
assert F(9,2) < upper < F(44,5) < previous < other < 9
print(f'R = {R} = {float(R):.12f}')
print(f'b = {b} = {float(b):.12f}')
print(f'E = {E} = {float(E):.12f}')
print(f'Gamma ceiling = {G} = {float(G):.12f}')
print(f'alpha = {alpha} = {float(alpha):.12f}')
print(f'Optimal endpoint tilt = {s_opt} = {float(s_opt):.12f}')
print(f'New universal upper bound = {upper} = {float(upper):.12f}')
print(f'Stronger supplied upper bound = {previous} = {float(previous):.12f}')
print(f'Other supplied upper bound = {other} = {float(other):.12f}')
print(f'Upper endpoint decrease = {previous-upper} = {float(previous-upper):.12f}')
print(f'New interval width = {upper-F(9,2)} = {float(upper-F(9,2)):.12f}')
print(f'Relative reduction in prior interval width = '
      f'{float((previous-upper)/(previous-F(9,2)))*100:.8f}%')
print('All exact checks passed.')

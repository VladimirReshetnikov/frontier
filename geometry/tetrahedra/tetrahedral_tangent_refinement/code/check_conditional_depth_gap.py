#!/usr/bin/env python3
"""Exact constants for the conditional depth-gap lemma.

Scope: theta <= 13/8 and 0 <= e <= 7/100. This authorizes an analytic
normalization; the separate finite contact alternative is not checked here.
"""
from fractions import Fraction as F
import json

k = F(31, 200)
e_max = F(7, 100)
U = F(221, 100)
product_upper = F(27, 20)*(F(307, 100)-F(27, 20))**2/4
assert F(39, 8) < U**2
assert product_upper == F(49923, 50000) < 1

t = F(7, 20)
log_upper = sum(((-1)**(j+1))*t**j/j for j in range(1, 6))
log_threshold = t-F(2, 5)*t*t
assert log_upper == F(7208173, 24000000)
assert log_threshold == F(301, 1000)
assert log_threshold-log_upper == F(15827, 24000000) > 0

contact_variance = 2*U*U-6*U+6
assert contact_variance == F(12541, 5000)
assert -2*U+F(4, 3)*F(307, 100) < 0
rhs = 1-F(307, 300)*k*e_max
radicand = F(5, 2)*contact_variance*k
assert rhs == F(5933381, 6000000) > 0
assert radicand == F(388771, 400000)
margin = rhs*rhs-radicand
assert margin == F(215620091161, 36000000000000) > 0
assert 1-2*k*e_max > 0


def gamma(e):
    q = k*e*e
    h = e-q
    s = 3+q
    return 2*(1-h*s*s/3+h*h*s-h**3)


def value(x):
    return {"exact": str(x), "decimal": float(x)}


theta = F(13, 8)
e = F(553, 8192)
assert e <= e_max
assert gamma(e) > theta
assert gamma(F(554, 8192)) < theta
feasible_k = [j for j in range(574)
              if F(j, 8192) <= e_max and gamma(F(j, 8192)) >= theta]
assert max(feasible_k) == 553

print(json.dumps({
    "status": "PASS: all conditional depth-gap rational checks",
    "scope": {"theta_at_most": "13/8", "e_at_most": "7/100",
              "does_not_certify_finite_contact_alternative": True},
    "diagonal_gain_coefficient": str(k),
    "coordinate_cap_square_margin": value(U*U-F(39, 8)),
    "product_upper": value(product_upper),
    "log_inequality_endpoint_margin": value(log_threshold-log_upper),
    "contact_variance_upper": value(contact_variance),
    "Cauchy_contradiction_squared_margin": value(margin),
    "theta": str(theta),
    "e": str(e),
    "D": str(2+e),
    "Gamma": value(gamma(e)),
    "Gamma_minus_theta": value(gamma(e)-theta),
}, indent=2))

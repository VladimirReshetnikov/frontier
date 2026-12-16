#!/usr/bin/env python3
"""Independent integer-polynomial checksum of the new depth-gap endpoint.

Uses seven exact evaluations to identify degree-at-most-six polynomials,
then evaluates the proposed theorem parameters in Horner form. This is
an arithmetic audit, not a certificate of the contact alternative.
"""
from fractions import Fraction as F
import json

# Ascending coefficients of 46875 * Gamma(e), derived by direct expansion.
coeff = (93750, -281250, 303750, -153750, 33000, -3200, 112)


def horner(x):
    y = F(0)
    for c in reversed(coeff):
        y = y*x + c
    return y / 46875


def unexpanded(x):
    q = 2*x*x/25
    h = x-q
    s = 3+q
    return 2*(1-h*s*s/3+h*h*s-h*h*h)


# Both expressions have degree at most six. Seven distinct exact points
# establish the polynomial identity, independently of coefficient convolution.
for k in range(7):
    assert horner(F(k)) == unexpanded(F(k))

theta = F(13, 8)
e = F(550, 8192)
D = 2+e
G = horner(e)
assert G == F(479733049575688326237, 295147905179352825856)
assert G-theta == F(117703659239984221, 295147905179352825856)
assert G > theta
assert horner(F(551, 8192)) < theta
assert F(3527,1000)**3 < 27*theta <= F(3528,1000)**3
assert D == F(16934,8192)

# Independent rational check for the optional radical-free tangent proof.
delta = F(9,100)
assert 36*delta**3+1525*delta < 225

print(json.dumps({
    "status": "PASS",
    "scope": "Independent analytic endpoint arithmetic only",
    "gamma_integer_coefficients_ascending": list(coeff),
    "gamma_common_denominator": 46875,
    "identity_check": "seven distinct rational evaluations, degree at most six",
    "theta": str(theta), "e": str(e), "D": str(D),
    "Gamma": str(G), "Gamma_minus_theta": str(G-theta),
    "R": "441/125",
}, indent=2))

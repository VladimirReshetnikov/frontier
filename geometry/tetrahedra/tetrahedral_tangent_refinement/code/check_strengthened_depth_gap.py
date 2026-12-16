#!/usr/bin/env python3
"""Exact rational checks for the strengthened analytic depth-gap lemma.

This checks the numerical constants and polynomial identities in the proof.
It is not a verifier of the separate finite contact alternative.
Only Python's standard library is required.
"""
from fractions import Fraction as F
import json


def H(h, s):
    return 1 - h * s * s / 3 + h * h * s - h ** 3


def gamma(e):
    q = F(2, 25) * e * e
    h = e - q
    return 2 * H(h, 3 + q)


def display(x):
    return {"exact": str(x), "decimal": float(x)}


def add(a, b):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0)
            + (b[i] if i < len(b) else 0) for i in range(n)]


def neg(a):
    return [-x for x in a]


def sub(a, b):
    return add(a, neg(b))


def mul(a, b):
    r = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i+j] += x*y
    return r


def scale(a, x):
    return [x*y for y in a]


def normalize(a):
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


e_max = F(9, 100)
t_upper = F(203, 200)
q_ratio_lower = 1 / (3*t_upper*(t_upper+1)**2)
assert q_ratio_lower == F(8000000, 98907081)
assert q_ratio_lower > F(2, 25)

entry_product_upper = F(7, 10) * F(239, 100)**2 / 4
assert entry_product_upper == F(399847, 400000) < 1

B_lower = 1 - e_max*F(309, 100)**2/3 - e_max**3
c_lower = F(61, 100)**2
b_upper = F(2, 3)*e_max*F(309, 100)
u_upper = 1+3*F(49, 100)*e_max
assert B_lower == F(178207, 250000) > F(7, 10)
assert b_upper < F(1, 5)
assert u_upper == F(11323, 10000) < F(6, 5)
derivative_numerator_lower = 3*c_lower*F(7, 10)-F(1, 5)*F(6, 5)
assert derivative_numerator_lower == F(54141, 100000) > 0

# Compare the degree-six expressions as coefficient arrays over Q[e].
one = [F(1)]
ep = [F(0), F(1)]
qp = [F(0), F(0), F(2, 25)]
hp = sub(ep, qp)
sp = add([F(3)], qp)
Hp = sub(add(sub(one, scale(mul(hp, mul(sp, sp)), F(1, 3))),
             mul(mul(hp, hp), sp)), mul(mul(hp, hp), hp))
base = mul(mul(sub(one, ep), sub(one, ep)), sub(one, ep))
expanded = add(add(add(base, mul([F(3), F(-8), F(4)], qp)),
                       mul([F(5), F(-16, 3)], mul(qp, qp))),
                   scale(mul(mul(qp, qp), qp), F(7, 3)))
assert normalize(Hp) == normalize(expanded)

targets = [F(81, 50), F(13, 8), F(163, 100), F(33, 20)]
parameters = []
for theta in targets:
    feasible_k = [k for k in range(738)
                  if F(k, 8192) <= e_max and gamma(F(k, 8192)) >= theta]
    k = max(feasible_k)
    e = F(k, 8192)
    parameters.append({"theta": str(theta), "e_numerator_over_8192": k,
                       "D_numerator_over_8192": 16384+k,
                       "gamma": display(gamma(e)),
                       "margin": display(gamma(e)-theta)})

main_e = F(550, 8192)
assert gamma(main_e) > F(13, 8)
assert gamma(F(551, 8192)) < F(13, 8)

print(json.dumps({
    "status": "PASS: rational constants and polynomial identity",
    "scope": "Analytic depth gap only; no finite contact alternative implied",
    "q_ratio_lower": display(q_ratio_lower),
    "entry_product_upper": display(entry_product_upper),
    "B_lower": display(B_lower),
    "derivative_numerator_lower": display(derivative_numerator_lower),
    "Gamma_polynomial_coefficients": [str(2*x) for x in normalize(Hp)],
    "parameters": parameters,
}, indent=2))

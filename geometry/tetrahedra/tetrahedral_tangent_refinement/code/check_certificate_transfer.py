#!/usr/bin/env python3
"""Exact scalar audit for the certificate-preserving analytic improvement.

The geometric theorem reuses the supplied retained-depth finite alternative
at theta0=81/50,D0=16939/8192,R0=881/250. This script does not replace or
rerun that exhaustive certificate.
"""
from fractions import Fraction as F
import json

theta0 = F(81, 50)
D0 = F(16939, 8192)
R0 = F(881, 250)
theta = F(8101, 5000)
e1 = F(561, 8192)
D1 = 2+e1
kappa = D0/D1
R = F(8809, 2500)
G = F(523, 250)
M = kappa*R+(1-kappa)*G
q = F(31, 200)*e1*e1
h = e1-q
s = 3+q
gamma = 2*(1-h*s*s/3+h*h*s-h*h*h)
assert D1 == F(16945, 8192)
assert kappa == F(16939, 16945)
assert theta <= F(13, 8) and 0 < e1 < F(7, 100)
assert 0 < kappa < 1 and 0 < G < R < R0
margins = {
    "strengthened_gap": gamma-theta,
    "scaled_mixed_pair_threshold": theta0-(1+kappa*(theta-1)),
    "elementary_contact_margin": 2*(1-kappa)/3-(theta-theta0),
    "reflected_budget_square": (G+3)**2-16*theta,
    "volume_ceiling_cube": R**3-27*theta,
    "corner_budget_cube": 27*theta0-M**3,
    "old_defect_ceiling": R0-R,
}
assert all(x > 0 for x in margins.values())

# Independent check that the inherited five rectangles are indeed an
# outer cover of the scaled mixed-pair region at theta0.
assert (1+F(545600, 2_000_000))**2 >= theta0
old_mid = (theta0/(1+F(1,2)*F(545600,1_000_000))-1)/F(1,2)
old_high = (theta0/(1+F(643,1000)*F(582800,1_000_000))-1)/F(357,1000)
assert old_mid <= F(545569,1_000_000)
assert old_high <= F(499732,1_000_000)
assert F(620000,1_000_000) == theta0-1

print(json.dumps({
    "status": "PASS: exact scalar comparisons for certificate-preserving transfer",
    "dependency": "Supplied completed finite alternative at theta0,D0,R0; no new forest claimed",
    "old_constants": {"theta0": str(theta0), "D0": str(D0), "R0": str(R0)},
    "new_constants": {"theta": str(theta), "e1": str(e1), "D1": str(D1),
                      "kappa": str(kappa), "R": str(R), "G": str(G), "M": str(M)},
    "conditional_gap_coefficient": "31/200",
    "conditional_gap_requirements": {"theta_at_most": "13/8", "e1_at_most": "7/100"},
    "Gamma_31_over_200": str(gamma),
    "strict_margins": {name: str(x) for name, x in margins.items()},
    "old_upper_approximation": 9/float(theta0)**(1/3),
    "new_upper_approximation": 9/float(theta)**(1/3),
}, indent=2))

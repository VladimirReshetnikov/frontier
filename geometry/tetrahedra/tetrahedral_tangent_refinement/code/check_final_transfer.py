#!/usr/bin/env python3
"""Exact scalar audit for the final, frozen tetrahedral transfer.

Target theta=162511/100000. The proof depends on the completed 729-case
finite contact alternative at theta0=13/8,D0=16934/8192,R0=3528/1000.
This script checks the new analytic transfer and the nine-rectangle cover;
it does not execute or replace that finite traversal.

Only Python's standard library is required. Decimal values are explanatory
and never authorize acceptance.
"""
from fractions import Fraction as F
from decimal import Decimal, localcontext
import json


def gamma_conditional(e):
    q = F(31, 200)*e*e
    h = e-q
    s = 3+q
    return 2*(1-h*s*s/3+h*h*s-h**3)


theta_cap = F(813, 500)
theta0 = F(13, 8)
D0 = F(16934, 8192)
R0 = F(3528, 1000)
theta = F(162511, 100000)
e1 = F(553, 8192)
D1 = 2+e1
kappa = D0/D1
R = F(352709, 100000)
G = F(21, 10)
M = kappa*R+(1-kappa)*G

assert D1 == F(16937, 8192)
assert kappa == F(16934, 16937)
assert M == F(2986702103, 846850000)
assert 0 < e1 <= F(7, 100)
assert 1 < theta0 < theta <= theta_cap
assert 0 < kappa < 1 and 0 < G < R < R0

# The only theta-dependent step in the conditional diagonal proof is
# (1+alpha_i)^2 <= 3*theta < (221/100)^2. Its new permitted range is exact.
assert F(221, 100)**2-3*theta_cap == F(61, 10000) > 0

# The remaining constants of the conditional proof are unchanged.
assert F(27, 20)*(F(307, 100)-F(27, 20))**2/4 == F(49923, 50000) < 1
t = F(7, 20)
log_upper = sum(((-1)**(j+1))*t**j/j for j in range(1, 6))
assert t-F(2, 5)*t*t-log_upper == F(15827, 24000000) > 0
U = F(221, 100)
assert 2*U*U-6*U+6 == F(12541, 5000)
assert -2*U+F(4, 3)*F(307, 100) < 0
rho = 1-F(307, 300)*F(31, 200)*F(7, 100)
assert rho > 0
assert rho*rho-F(388771, 400000) == F(215620091161, 36000000000000) > 0

gamma = gamma_conditional(e1)
margins = {
    "conditional_theta_range": theta_cap-theta,
    "original_coordinate_cap": F(221, 100)**2-3*theta_cap,
    "conditional_depth_gap": gamma-theta,
    "scaled_mixed_pair_threshold": theta0-(1+kappa*(theta-1)),
    "elementary_contact_margin": 2*(1-kappa)/3-(theta-theta0),
    "reflected_budget_square": (G+3)**2-16*theta,
    "volume_ceiling_cube": R**3-27*theta,
    "corner_budget_cube": 27*theta0-M**3,
    "base_defect_ceiling": R0-R,
}
assert all(x > 0 for x in margins.values())
assert margins["scaled_mixed_pair_threshold"] == F(613, 846850000)
assert margins["elementary_contact_margin"] == F(13693, 1693700000)
assert margins["reflected_budget_square"] == F(103, 12500)
assert margins["volume_ceiling_cube"] == F(312995536829, 10**15)
assert margins["corner_budget_cube"] == F(3735162416183336798353273,
                                          607322646119125000000000000)

# The scaled excursions satisfy the base-theorem mixed-pair constraints.
# Check the exact outer cover used in that base finite theorem.
base_caps = [
    (625000,468499),(468499,625000),
    (606150,502966),(502966,606150),
    (587300,528658),(528658,587300),
    (568450,549420),(549420,568450),
    (549600,549600),
]
assert F(625000, 10**6) == theta0-1
assert (1+F(549600, 2*10**6))**2 >= theta0
bins = [
    (549600,568450,F(1,2),549420),
    (568450,587300,F(283,500),528658),
    (587300,606150,F(321,500),502966),
    (606150,625000,F(371,500),468499),
]
cover_margins = []
for lo, hi, w, cap in bins:
    exact_small_cap = (theta0/(1+w*F(lo, 10**6))-1)/(1-w)
    margin = F(cap, 10**6)-exact_small_cap
    assert margin > 0
    cover_margins.append(str(margin))


def endpoint(th):
    with localcontext() as context:
        context.prec = 50
        x = Decimal(th.numerator)/Decimal(th.denominator)
        return +(Decimal(9)*(-x.ln()/3).exp())


print(json.dumps({
    "status": "PASS: final frozen transfer scalar comparisons and base cover",
    "dependency": "Completed 729-case finite alternative at theta0=13/8; no new forest at final theta",
    "conditional_gap_range": {"theta_at_most": str(theta_cap), "e_at_most": "7/100"},
    "base_constants": {"theta0": str(theta0), "D0": str(D0), "R0": str(R0)},
    "final_constants": {"theta": str(theta), "e1": str(e1), "D1": str(D1),
                        "kappa": str(kappa), "R": str(R), "G": str(G), "M": str(M)},
    "Gamma_conditional": str(gamma),
    "strict_margins": {key: str(value) for key,value in margins.items()},
    "base_cap_rectangles_over_1000000": base_caps,
    "base_cover_margins": cover_margins,
    "base_upper_decimal": str(endpoint(theta0)),
    "final_upper_decimal": str(endpoint(theta)),
}, indent=2))

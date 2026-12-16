#!/usr/bin/env python3
"""Exact scalar audit for the new reflected-hull transfer.

This does not execute the finite certificate or prove the geometric lemmas.
It checks every rational parameter comparison in their application.
"""

from fractions import Fraction as F
from decimal import Decimal, localcontext
import json

theta0 = F(327, 200)
D0 = F(16922, 8192)
R0 = F(35343, 10000)
theta = F(81753, 50000)
e = F(16451, 250000)
d = F(32453, 500000)
Gamma = 2 + e
kappa = D0 / Gamma
R = F(1767133, 500000)
G = F(2114779, 10**6)
h = e - d

assert kappa == F(132203125, 132211456)
assert 0 < d < e < F(7, 100)
assert D0 < Gamma
assert 0 < kappa < 1
gap = 2 * (1 - d * (3 + h)**2 / 3 + d*d*(3 + h) - d**3)
margins = {
    "depth_gap_minus_target": gap - theta,
    "paired_excursion_transfer": theta0 - (F(2, 3) + kappa * (theta - F(2, 3))),
    "row_cap_transfer": theta0 - theta * (1 + 2*kappa) / 3,
    "volume_ceiling": R**3 - 27*theta,
    "reflected_budget_ceiling_squared": ((G + 3) / 4)**2 - theta,
    "R_minus_G": R - G,
    "corner_transfer_cubed": 27*theta0 - (kappa*R + (1-kappa)*G)**3,
    "defect_transfer": R0 - 1 - D0 - (kappa*kappa*(R-1) + D0*(1-2*kappa)),
}
assert all(value > 0 for value in margins.values())
assert margins["corner_transfer_cubed"] > F(17, 10000)
assert margins["defect_transfer"] > F(9, 100000)

# The exact radicand, with a numerical display that plays no proof role.
upper_cube = 729 / theta
assert upper_cube == F(12150000, 27251)
assert F(7639495, 10**6)**3 > upper_cube
with localcontext() as ctx:
    ctx.prec = 75
    upper = (Decimal(upper_cube.numerator) / Decimal(upper_cube.denominator)) ** (Decimal(1)/3)
    previous = (Decimal(48600000) / Decimal(108667)) ** (Decimal(1)/3)
    reduction = previous - upper
    relative = reduction / (previous - Decimal('4.5'))
    display = {
        "upper_endpoint": str(upper),
        "previous_endpoint": str(previous),
        "absolute_reduction": str(reduction),
        "fraction_of_previous_interval_removed": str(relative),
    }

result = {
    "scope": "Rational transfer comparisons only; the finite contact alternative and geometric lemmas are separate premises.",
    "base": {"theta0": str(theta0), "D0": str(D0), "R0": str(R0)},
    "parameters": {key: str(value) for key, value in {
        "theta": theta, "e": e, "d": d, "Gamma": Gamma,
        "kappa": kappa, "R": R, "G": G,
    }.items()},
    "positive_margins": {key: {"exact": str(value), "decimal": float(value)} for key, value in margins.items()},
    "endpoint_cube": str(upper_cube),
    "display": display,
    "passed": True,
}
print(json.dumps(result, indent=2))

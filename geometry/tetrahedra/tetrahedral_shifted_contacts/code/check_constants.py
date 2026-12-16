#!/usr/bin/env python3
"""Additional exact base constants and certified decimal display intervals."""
from fractions import Fraction as F
from decimal import Decimal, localcontext
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parent.parent


def psi(e):
    return 2-6*e+F(36,5)*e**2-F(608,125)*e**3+F(1208,625)*e**4-F(2,5)*e**5+F(4,125)*e**6


def ceil_fraction(value):
    return -(-value.numerator // value.denominator)


theta0, theta = F(327,200), F(102191,62500)
D, e0, R0 = F(8461,4096), F(269,4096), F(35343,10000)
q = 1 << 20
assert D == 2 + e0 and D*q == 2166016
assert F(321,5000) < e0 < F(7,100)
assert theta0 < theta < F(4107,2500)
assert psi(e0) > theta0
assert R0**3 > 27*theta0
Rhat = F(ceil_fraction(q*R0), q)
tau = Rhat**3/27
C = F(ceil_fraction(1_000_000*(R0-1-D)), 1_000_000)
assert C == F(468627,1_000_000)
assert C > R0-1-D > 0
assert tau > theta0
assert (D+1)**2 > 3*theta0  # Each admissible a_i is strictly smaller than D.

with localcontext() as ctx:
    ctx.prec = 80
    endpoints = {}
    targets = {"compatibility":F(1621,1000), "tangent":F(162511,100000),
               "coupling":F(326001,200000), "new_base":theta0, "new_final":theta}
    for name, target in targets.items():
        cube = 729/target
        estimate = (Decimal(cube.numerator)/Decimal(cube.denominator))**(Decimal(1)/3)
        scale = 10**24
        lower = F(int(estimate*scale), scale)
        upper = lower + F(1,scale)
        assert lower**3 < cube < upper**3
        endpoints[name] = {"cube_exact":str(cube),"decimal_display":str(estimate),
                           "certified_lower":str(lower),"certified_upper":str(upper)}
    old = Decimal(endpoints["coupling"]["decimal_display"])
    new = Decimal(endpoints["new_final"]["decimal_display"])
    displays = {"endpoint_decrease":str(old-new),
                "interval_width_reduction_percent":str(100*(old-new)/(old-Decimal('4.5')))}

result = {"status":"PASS", "theta0":str(theta0), "theta":str(theta),
          "D":str(D), "e0":str(e0), "R0":str(R0), "Rhat":str(Rhat),
          "tau":str(tau), "C":str(C), "base_depth_gap_margin":str(psi(e0)-theta0),
          "base_volume_ceiling_margin":str(R0**3-27*theta0),
          "rounded_corner_margin":str(tau-theta0),
          "rounded_defect_margin":str(C-(R0-1-D)),
          "endpoints":endpoints, "comparison_displays":displays}
print(json.dumps(result, indent=2))

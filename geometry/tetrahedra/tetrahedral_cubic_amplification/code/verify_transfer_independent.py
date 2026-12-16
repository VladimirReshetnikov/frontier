#!/usr/bin/env python3
"""Independent exact saturated reflected-transfer audit.

Read the frozen analytic parameter file. The supplied finite premise is
fixed at theta0=41/25, D0=529/256. Integer Newton cube roots and isqrt
give independently calculated outward R,G bounds and endpoint enclosures.
No primary checker is imported, and no floating-point value is used.
The analytic depth theorem and completed finite theorem remain separate
premises. In particular a zero endpoint pair margin is allowed only
with the strict-depth transfer argument recorded in the output.
"""

from decimal import Decimal, localcontext
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
import argparse
import hashlib
import json


def require(condition, message):
    if not condition:
        raise ValueError(message)


def cube_root_floor(n):
    require(n >= 0, "Cube-root argument is negative")
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + 2) // 3)
    while True:
        following = (2 * x + n // (x * x)) // 3
        if following >= x:
            break
        x = following
    while x ** 3 > n:
        x -= 1
    while (x + 1) ** 3 <= n:
        x += 1
    require(x ** 3 <= n < (x + 1) ** 3, "Integer Newton root verification failed")
    return x


def outward_root(value, degree, scale):
    value = Q(value)
    require(value > 0 and degree in (2, 3) and scale > 0, "Root domain")
    numerator = value.numerator * scale ** degree
    denominator = value.denominator
    integer_part = numerator // denominator
    floor = isqrt(integer_part) if degree == 2 else cube_root_floor(integer_part)
    require(floor ** degree * denominator <= numerator
            < (floor + 1) ** degree * denominator, "Rational root floor failed")
    ceiling = floor if floor ** degree * denominator == numerator else floor + 1
    return Q(ceiling, scale)


def decimal(value, digits=55):
    value = Q(value)
    with localcontext() as context:
        context.prec = digits
        return str(Decimal(value.numerator) / Decimal(value.denominator))


def pack(value):
    value = Q(value)
    return {"exact": str(value), "decimal": decimal(value)}


def strict_cube_enclosure(cube, scale):
    upper = outward_root(cube, 3, scale)
    lower = upper - Q(1, scale)
    require(lower ** 3 < cube < upper ** 3, "Requested strict cube enclosure failed")
    return lower, upper


def audit(parameter_path):
    raw = parameter_path.read_bytes()
    p = json.loads(raw)["global"]
    theta = Q(p["theta"])
    e = Q(p["e"])
    theta0 = Q(p["finite_theta"])
    D0 = Q(p["finite_depth"])
    require(theta0 == Q(41, 25) and D0 == Q(529, 256),
            "This audit uses the supplied completed finite theorem only")
    R0 = Q(35379, 10000)
    Rhat = Q(-(-(2 ** 20 * R0).numerator // (2 ** 20 * R0).denominator), 2 ** 20)
    tau0 = Rhat ** 3 / 27
    C0 = Q(235747, 500000)
    require(Rhat == Q(1854879, 524288) and tau0 > theta0,
            "Finite outward corner threshold mismatch")
    require(C0 > R0 - 1 - D0, "Finite outward defect threshold mismatch")

    Gamma = 2 + e
    kappa = D0 / Gamma
    require(1 < theta0 < theta < 2 and Gamma > D0 and 0 < kappa < 1,
            "Transfer parameter domain")
    R = outward_root(27 * theta, 3, 10 ** 12)
    G = outward_root(16 * theta, 2, 10 ** 12) - 3
    require(R ** 3 >= 27 * theta and (G + 3) ** 2 >= 16 * theta
            and G > 0 and R > G, "Outward mixed-volume bounds failed")
    paired_margin = theta0 - (Q(2, 3) + kappa * (theta - Q(2, 3)))
    require(paired_margin == 0, "Final target is not the stated exact paired endpoint")
    margins = {
        "paired_endpoint": paired_margin,
        "row_cap": theta0 - theta * (1 + 2 * kappa) / 3,
        "corner": 27 * theta0 - (kappa * R + (1 - kappa) * G) ** 3,
        "defect": R0 - 1 - D0
                  - (kappa ** 2 * (R - 1) + D0 * (1 - 2 * kappa)),
    }
    require(all(x >= 0 for x in margins.values()), "Reflected-transfer inequality failed")
    require(theta - Q(2, 3) > 0 and theta0 - 1 > 0,
            "Strict actual-pair transfer requires both positive slopes")

    old_theta = Q(40694834, 24796875)
    old_cube = Q(18076921875, 40694834)
    new_cube = Q(729) / theta
    require(old_cube == Q(729) / old_theta and theta > old_theta,
            "No improvement over the newly supplied report")
    old_lo, old_hi = strict_cube_enclosure(old_cube, 10 ** 15)
    new_lo, new_hi = strict_cube_enclosure(new_cube, 10 ** 15)
    gain_lo, gain_hi = old_lo - new_hi, old_hi - new_lo
    require(gain_lo > 0, "Endpoint improvement is not certified by exact cubes")
    percent_lo = 100 * gain_lo / (old_hi - Q(9, 2))
    percent_hi = 100 * gain_hi / (old_lo - Q(9, 2))
    return {
        "status": "PASS",
        "scope": "Independent exact scalar transfer. Analytic depth authorization and completed finite theorem are separate premises.",
        "parameter_sha256": hashlib.sha256(raw).hexdigest(),
        "parameters": {name: pack(value) for name, value in
                       {"theta": theta, "e": e, "theta0": theta0, "D0": D0,
                        "R0": R0, "Rhat0": Rhat, "tau0": tau0, "C0": C0,
                        "Gamma": Gamma, "kappa": kappa, "R": R, "G": G}.items()},
        "margins": {name: pack(value) for name, value in margins.items()},
        "strictness": {
            "analytic_premise": "D_orig > Gamma, hence lambda=D0/D_orig<kappa",
            "identity": "2/3+lambda*(theta-2/3)=theta0-(kappa-lambda)*(theta-2/3)",
            "positive_pair_slope": str(theta - Q(2, 3)),
            "other_clipping_branch_margin": str(theta0 - 1),
            "conclusion": "Both branches of the clipped complementary-pair bound are strictly below theta0 for the actual lambda, despite zero endpoint margin.",
        },
        "endpoint_cube": str(new_cube),
        "new_endpoint_strict_interval": [decimal(new_lo), decimal(new_hi)],
        "input_endpoint_strict_interval": [decimal(old_lo), decimal(old_hi)],
        "absolute_improvement_strict_interval": [decimal(gain_lo), decimal(gain_hi)],
        "interval_width_reduction_percent_strict_interval":
            [decimal(percent_lo), decimal(percent_hi)],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--params", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    arguments = parser.parse_args()
    result = audit(arguments.params)
    arguments.output.parent.mkdir(parents=True, exist_ok=True)
    arguments.output.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))

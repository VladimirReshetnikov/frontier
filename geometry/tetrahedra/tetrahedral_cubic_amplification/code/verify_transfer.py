#!/usr/bin/env python3
"""Exact reflected transfer at the paired-excursion endpoint.

Proof acceptance uses integers and fractions. Decimal values only describe
already verified algebraic quantities. The analytic depth theorem and the
supplied finite theorem are separate dependencies.
"""
from decimal import Decimal, localcontext
from fractions import Fraction as F
from pathlib import Path
import argparse
import hashlib
import json

ROOT = Path(__file__).resolve().parents[1]


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def ceil_root(value, degree):
    require(value > 0, "Positive radicand required.")
    lo, hi = 0, 1
    while hi**degree * value.denominator < value.numerator:
        hi *= 2
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if mid**degree * value.denominator >= value.numerator:
            hi = mid
        else:
            lo = mid
    require((hi-1)**degree < value <= hi**degree, "Root enclosure failed.")
    return hi


def dec(value):
    return str(Decimal(value.numerator) / Decimal(value.denominator))


def encode(value):
    return {"exact": str(value), "decimal": dec(value)}


def decimal_cube_root(value):
    value = Decimal(value.numerator) / Decimal(value.denominator)
    root = Decimal(8)
    for _ in range(60):
        root = (2*root + value / (root*root))/3
    return root


def verify(parameters):
    global_data = json.loads(parameters.read_text())["global"]
    theta, e = F(global_data["theta"]), F(global_data["e"])
    theta0, D0 = F(global_data["finite_theta"]), F(global_data["finite_depth"])
    require(theta0 == F(41, 25) and D0 == F(529, 256),
            "This audit is specialized to the supplied finite theorem.")
    Gamma, R0 = 2+e, F(35379, 10000)
    kappa = D0/Gamma
    require(theta == F(2, 3) + (theta0-F(2, 3))/kappa,
            "The target must be the exact paired-excursion endpoint.")
    scale = 10**12
    R = F(ceil_root(27*theta*scale**3, 3), scale)
    G = F(ceil_root(16*theta*scale**2, 2), scale)-3
    margins = {
        "Gamma_above_D0": Gamma-D0,
        "R0_cube": R0**3-27*theta0,
        "R_cube": R**3-27*theta,
        "G_square": (G+3)**2-16*theta,
        "R_above_G": R-G,
        "paired_excursion": theta0-(F(2,3)+kappa*(theta-F(2,3))),
        "row_cap": theta0-theta*(1+2*kappa)/3,
        "corner_budget": 27*theta0-(kappa*R+(1-kappa)*G)**3,
        "defect_budget": R0-1-D0
            -(kappa*kappa*(R-1)+D0*(1-2*kappa)),
    }
    require(1 < theta0 < theta < 2 and 0 < kappa < 1,
            "Target range or contraction is invalid.")
    require(margins["paired_excursion"] == 0, "Pair endpoint is not exact.")
    for key, value in margins.items():
        if key != "paired_excursion":
            require(value > 0, "Nonpositive margin: "+key)
    old_cube = F(18076921875, 40694834)
    cube = F(729)/theta
    require(cube < old_cube, "No improvement over the latest supplied report.")
    with localcontext() as context:
        context.prec = 75
        upper = decimal_cube_root(cube)
        old = decimal_cube_root(old_cube)
        floor = int(upper*10**15)
        low, high = F(floor, 10**15), F(floor+1, 10**15)
        require(low**3 < cube < high**3, "Decimal enclosure failed.")
        result = {
            "status": "PASS",
            "scope": "Exact scalar transfer and endpoint comparison; analytic and finite premises are separate.",
            "parameter_sha256": hashlib.sha256(parameters.read_bytes()).hexdigest(),
            "parameters": {k: encode(v) for k,v in {
                "theta": theta, "e": e, "theta0": theta0, "D0": D0,
                "Gamma": Gamma, "kappa": kappa, "R0": R0,
                "R": R, "G": G, "upper_endpoint_cubed": cube,
                "previous_upper_endpoint_cubed": old_cube,
            }.items()},
            "margins": {k: encode(v) for k,v in margins.items()},
            "endpoint_interval": [str(low), str(high)],
            "below_7_63": cube < F(763,100)**3,
            "strictness": "D_original>Gamma implies lambda<kappa; the exact zero endpoint pair margin therefore gives the required strict actual inequality.",
            "display": {
                "upper_endpoint": str(upper),
                "previous_upper_endpoint": str(old),
                "decrease": str(old-upper),
                "previous_width": str(old-Decimal("4.5")),
                "new_width": str(upper-Decimal("4.5")),
                "width_reduction_percent": str(100*(old-upper)/(old-Decimal("4.5"))),
            },
        }
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--params", type=Path,
                        default=ROOT/"code/depth_strata_parameters.json")
    parser.add_argument("--output", type=Path,
                        default=ROOT/"verification/transfer.json")
    args = parser.parse_args()
    result = verify(args.params)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps({"status": result["status"], "display": result["display"],
                      "below_7_63": result["below_7_63"],
                      "paired_margin": result["margins"]["paired_excursion"]},
                     indent=2))


if __name__ == "__main__":
    main()

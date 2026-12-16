#!/usr/bin/env python3
"""Exact reflected transfer and algebraic endpoint comparisons.

All acceptance tests use integers or fractions. Decimal values are displays.
The analytic certificate and complete finite theorem are separate premises.
"""
from fractions import Fraction as F
from decimal import Decimal, localcontext
from pathlib import Path
import argparse
import hashlib
import json


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def ceil_root(x, power):
    require(x > 0, "Positive radicand required")
    lo, hi = 0, 1
    while hi**power * x.denominator < x.numerator:
        hi *= 2
    while hi-lo > 1:
        mid = (lo+hi)//2
        if mid**power * x.denominator < x.numerator:
            lo = mid
        else:
            hi = mid
    require((hi-1)**power < x <= hi**power, "Invalid root enclosure")
    return hi


def cube_root_decimal(x):
    a = Decimal(x.numerator)/Decimal(x.denominator)
    y = Decimal(8)
    for _ in range(70):
        y = (2*y+a/(y*y))/3
    return y


def string_tree(x):
    if isinstance(x, F):
        return str(x)
    if isinstance(x, dict):
        return {k:string_tree(v) for k,v in x.items()}
    if isinstance(x, (list,tuple)):
        return [string_tree(v) for v in x]
    return x


def verify(parameters):
    data = parameters.read_bytes()
    p = {k:F(v) for k,v in json.loads(data)["global"].items()}
    theta, e, theta0, D0 = [p[k] for k in
                           ("theta","e","finite_theta","finite_depth")]
    require(theta0 in (F(41,25),F(821,500)), "Unsupported finite theorem")
    require(D0 == F(529,256), "Unexpected retained depth")
    Gamma = 2+e
    kappa = D0/Gamma
    R0 = F(ceil_root(27*theta0*10**12,3),10**4)
    require(R0 == (F(35379,10000) if theta0==F(41,25) else F(35393,10000)),
            "Finite root budget mismatch")
    R = F(ceil_root(27*theta*10**36,3),10**12)
    G = F(ceil_root(16*theta*10**24,2),10**12)-3
    require(theta == F(2,3)+(theta0-F(2,3))/kappa,
            "Target is not the exact paired-excursion endpoint")
    require(1 < theta0 < theta < 2 and 0 < kappa < 1, "Invalid target range")
    margins = {
        "Gamma_above_D0": Gamma-D0,
        "R0_cube": R0**3-27*theta0,
        "R_cube": R**3-27*theta,
        "G_square": (G+3)**2-16*theta,
        "R_above_G": R-G,
        "paired_excursion": theta0-(F(2,3)+kappa*(theta-F(2,3))),
        "row_cap": theta0-theta*(1+2*kappa)/3,
        "corner_budget": 27*theta0-(kappa*R+(1-kappa)*G)**3,
        "defect_budget": R0-1-D0-(kappa*kappa*(R-1)+D0*(1-2*kappa)),
    }
    require(margins["paired_excursion"] == 0, "Pair endpoint is not exact")
    for name, value in margins.items():
        if name != "paired_excursion":
            require(value > 0, "Nonpositive margin: "+name)
    Q = 2**20
    Rhat = F(-((-Q*R0.numerator)//R0.denominator),Q)
    tau = Rhat**3/27
    raw_defect = R0-1-D0
    C0 = F(-((-10**6*raw_defect.numerator)//raw_defect.denominator),10**6)
    require(tau > theta0 and C0 >= raw_defect, "Outward finite thresholds failed")
    cube = 729/theta
    previous = F(2008546875,4521778)
    require(cube < previous, "Does not improve strongest attachment")
    scale = 10**15
    top = ceil_root(cube*scale**3,3)
    low, high = F(top-1,scale),F(top,scale)
    require(low**3 < cube < high**3, "Strict decimal enclosure failed")
    with localcontext() as ctx:
        ctx.prec = 75
        upper, old = cube_root_decimal(cube),cube_root_decimal(previous)
        display = {
            "upper_endpoint":str(upper),
            "strongest_input":str(old),
            "decrease":str(old-upper),
            "new_interval_width":str(upper-Decimal("4.5")),
            "old_interval_width":str(old-Decimal("4.5")),
            "width_reduction_percent":str(100*(old-upper)/(old-Decimal("4.5"))),
        }
    return string_tree({
        "status":"PASS",
        "scope":"Exact scalar transfer; analytic and finite theorems separate",
        "parameter_sha256":hashlib.sha256(data).hexdigest(),
        "parameters":{"theta":theta,"e":e,"theta0":theta0,"D0":D0,
                      "Gamma":Gamma,"kappa":kappa,"R0":R0,"R":R,"G":G,
                      "Rhat":Rhat,"tau":tau,"C0":C0,"upper_cubed":cube},
        "margins":margins,
        "endpoint_interval":[low,high],
        "display":display,
        "strictness":"D_original>Gamma gives actual lambda<kappa, so the paired budget is strictly below theta0."
    })


if __name__ == "__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--params",type=Path,required=True)
    ap.add_argument("--output",type=Path,required=True)
    args=ap.parse_args()
    result=verify(args.params)
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps({"status":result["status"],"display":result["display"]},indent=2))


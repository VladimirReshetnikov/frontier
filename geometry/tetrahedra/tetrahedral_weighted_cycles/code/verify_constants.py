#!/usr/bin/env python3
"""Exact comparisons and certified decimal brackets for the enclosure bounds.

All comparisons and cube-root brackets use integers or Fraction. Decimal
arithmetic is used only to print explanatory approximations.
"""
from decimal import Decimal, localcontext
from fractions import Fraction as F
import json


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def cube_root_bracket(value, digits=55):
    scale = 10**digits
    lo, hi = 0, 20 * scale
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if mid**3 * value.denominator <= value.numerator * scale**3:
            lo = mid
        else:
            hi = mid
    lower, upper = F(lo, scale), F(hi, scale)
    require(lower**3 <= value < upper**3, "certified cube-root bracket")
    return lower, upper


def decimal(value):
    return str(Decimal(value.numerator) / Decimal(value.denominator))


def main():
    old = F(27000, 3281)
    lower = F(9, 2)
    new_cube = F(486)
    require(new_cube < old**3, "strict improvement over the newest report")
    require(new_cube > lower**3, "nonempty final interval")
    require(F(561, 500) < F(5, 4), "hexagon width is positive")
    require((1 + F(561, 500))**2 - F(9, 2) == F(721, 250000),
            "rational depth cap comparison")
    require(F(962, 625) < F(31, 20), "finite-family obstruction to 31/20")
    require(F(961, 625) < F(962, 625), "corner score controls obstruction")
    bracket = cube_root_bracket(new_cube)
    old_ma_bracket = cube_root_bracket(F(1215, 2))
    require(old_ma_bracket[1] < F(144, 17), "unrounded MA improvement")
    with localcontext() as context:
        context.prec = 65
        midpoint = sum(bracket, F(0)) / 2
        output = {
            "status": "ALL EXACT COMPARISONS PASSED",
            "lower_endpoint": str(lower),
            "new_upper_endpoint": "cube_root(486) = 9*cube_root(2/3)",
            "new_upper_certified_decimal_bracket": [decimal(x) for x in bracket],
            "strongest_supplied_upper": str(old),
            "strongest_supplied_upper_decimal": decimal(old),
            "new_interval_width_approx": decimal(midpoint-lower),
            "upper_endpoint_improvement_approx": decimal(old-midpoint),
            "interval_width_reduction_percent_approx": decimal(100*(old-midpoint)/(old-lower)),
            "old_MA_unrounded_upper_bracket": [decimal(x) for x in old_ma_bracket],
            "approximation_error_note": "Root brackets have width 10^-55; displayed comparison statistics use their midpoint.",
        }
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()

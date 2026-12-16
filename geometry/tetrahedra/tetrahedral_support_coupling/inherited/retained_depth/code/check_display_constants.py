#!/usr/bin/env python3
"""Exact cubic identities and high-precision explanatory decimal displays."""
from decimal import Decimal, localcontext
from fractions import Fraction
import json


def cube_root(value):
    value = Decimal(value)
    x = Decimal(8)
    for _ in range(100):
        nxt = (2*x + value/(x*x))/3
        if nxt == x:
            break
        x = nxt
    return x


assert Fraction(729)*Fraction(50,81) == 450
assert Fraction(729)*Fraction(20,31)-450 == Fraction(630,31) > 0
# These exact rational brackets also verify the displayed endpoint digits.
for lo, hi, cube in [
    (Fraction(7663094323935531,10**15),Fraction(7663094323935532,10**15),Fraction(450)),
    (Fraction(7776758455157885,10**15),Fraction(7776758455157886,10**15),Fraction(14580,31)),
]:
    assert lo**3 < cube < hi**3

with localcontext() as ctx:
    ctx.prec=70
    lower=Decimal(9)/2
    old=cube_root(Decimal(14580)/31)
    new=cube_root(450)
    intermediate=cube_root(Decimal(72900)/159)
    complementary=cube_root(Decimal(29160)/61)
    result={
        "status":"PASS",
        "new_upper_exact":"cube_root(450)",
        "new_upper":str(new),
        "old_stronger_upper":str(old),
        "old_complementary_upper":str(complementary),
        "intermediate_upper":str(intermediate),
        "lower":str(lower),
        "old_interval_width":str(old-lower),
        "new_interval_width":str(new-lower),
        "absolute_reduction":str(old-new),
        "interval_width_reduction_percent":str(100*(old-new)/(old-lower)),
        "upper_endpoint_reduction_percent":str(100*(old-new)/old),
    }
print(json.dumps(result,indent=2))

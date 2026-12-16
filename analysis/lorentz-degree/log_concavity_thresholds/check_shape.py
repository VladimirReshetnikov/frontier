#!/usr/bin/env python3
"""Exact positivity and strict log-concavity threshold for a quadratic power.

Run beside check.py with Python 3.9+. All coefficient and sign checks use
integer arithmetic. Decimal logarithms are used only in the printed summary.
"""
from decimal import Decimal, localcontext, ROUND_CEILING
from check import (ONE, ZERO, add, direct_coeff, half_coefficients, mul,
                   scale, sign)

PARAMETER = (1, (-5, 4))  # q=1, p=-5+4 sqrt(2), c=p/q


def strictly_log_concave(q, p, m, r):
    """Test positivity and each interior inequality on the full coefficient row."""
    left, middle = ZERO, ONE
    half = half_coefficients(q, p, m, r)
    next(half)  # constant coefficient
    for n, right in enumerate(half, 1):
        if sign(right) <= 0:
            return False
        if n >= 2:
            det = add(mul(middle, middle), scale(-1, mul(left, right)))
            if sign(det) <= 0:
                return False
        left, middle = middle, right
    # The mirrored neighbor of the center is either its other neighbor or
    # the central coefficient itself. In both cases strictness requires
    # a_floor(D/2) > a_floor(D/2)-1. Undo the q^n scaling at this comparison.
    return sign(add(middle, scale(-q, left))) > 0


def direct_test(q, p, m, r):
    """Independent full-row multinomial expansion, used only in small tests."""
    degree = 2*m+r
    row = [direct_coeff(q, p, m, r, n) for n in range(degree+1)]
    # q^n scaling preserves the sign of each adjacent determinant.
    return (all(sign(x) > 0 for x in row) and
            all(sign(add(mul(y, y), scale(-1, mul(x, z)))) > 0
                for x, y, z in zip(row, row[1:], row[2:])))


def shape_threshold(q, p, m, hint=None):
    # Strict log-concavity with positive coefficients is preserved by 1+z.
    # Bracket around the suggested value, using only exact tests.
    if hint is None:
        hint = 2*m
    if strictly_log_concave(q, p, m, hint):
        hi, step = hint, 1
        while hi-step >= 0 and strictly_log_concave(q, p, m, hi-step):
            hi -= step
            step *= 2
        lo = max(-1, hi-step)
    else:
        lo, step = hint, 1
        while not strictly_log_concave(q, p, m, lo+step):
            lo += step
            step *= 2
        hi = lo+step
    while hi-lo > 1:
        mid = (lo+hi)//2
        if strictly_log_concave(q, p, m, mid):
            hi = mid
        else:
            lo = mid
    return hi


def predicted_offset(m):
    """Real-valued asymptotic excess at c=4 sqrt(2)-5, for display only."""
    with localcontext() as ctx:
        ctx.prec = 60
        L = (1+Decimal(2).sqrt()).ln()
        return 1 + (2*Decimal(m).ln()+7*Decimal(2).ln())/L


def main():
    for q, p in ((5,(3,0)), (4,(3,0)), PARAMETER):
        for m in range(1, 6):
            for r in range(11):
                assert direct_test(q,p,m,r) == strictly_log_concave(q,p,m,r)
    print('Exact shape tests agree with independent full-row expansion')
    print('on all 165 small polynomials (three parameters).')
    print('\n  m     exact r     r-2m    predicted excess    ceil(predicted r)')
    q, p = PARAMETER
    for m in (1,2,5,10,20,40,80,150,300):
        r = shape_threshold(q,p,m)
        pred = predicted_offset(m)
        rounded = 2*m + int(pred.to_integral_value(rounding=ROUND_CEILING))
        print(f'{m:3}  {r:10}  {r-2*m:7}  {pred:18.5f}  {rounded:19}')


if __name__ == '__main__':
    main()

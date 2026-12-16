#!/usr/bin/env python3
"""Check consecutive third-order determinants in Q(sqrt(2)) at a=1."""
from decimal import Decimal, ROUND_CEILING, localcontext

from check import ZERO, add, half_coefficients, mul, scale, sign


def consecutive_third(row, k):
    """Determinant of the 3 by 3 Toeplitz matrix centered on row[k]."""
    def coefficient(i):
        return row[i] if 0 <= i < len(row) else ZERO
    b, c, d, e, f = (coefficient(i) for i in range(k-2, k+3))
    result = add(mul(d, mul(d, d)), mul(c, mul(c, f)))
    result = add(result, mul(b, mul(e, e)))
    result = add(result, scale(-2, mul(c, mul(d, e))))
    return add(result, scale(-1, mul(b, mul(d, f))))


def first_nonpositive(m, r):
    # q=1, so the recurrence yields the coefficients without rescaling.
    half = list(half_coefficients(1, (-5, 4), m, r))
    row = half + (half[::-1] if r % 2 else half[-2::-1])
    for k in range(len(half)):  # reciprocity supplies the second half
        value = sign(consecutive_third(row, k))
        if value <= 0:
            return f'k={k}, sign={value}'
    return 'all positive'


def predicted_index(m):
    with localcontext() as ctx:
        ctx.prec = 60
        ell = (1 + Decimal(2).sqrt()).ln()
        excess = 1 + (4*Decimal(m).ln() + 11*Decimal(2).ln())/ell
        return 2*m + int(excess.to_integral_value(rounding=ROUND_CEILING))


if __name__ == '__main__':
    print('c=4 sqrt(2)-5, order h=3; signs are exact')
    print('m      ceil forecast    test at forecast - 1     test at forecast')
    for m in (10, 50, 250, 500, 1000):
        r = predicted_index(m)
        print(f'{m:4}   {r:13}    {first_nonpositive(m, r-1):21}    {first_nonpositive(m, r)}')

#!/usr/bin/env python3
"""Exact coefficient checks for repeated quadratic factors. Python 3.9+, stdlib."""
from math import comb
from itertools import product


# A coefficient is a + b sqrt(2), stored as a pair of ordinary integers.
def add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def mul(x, y):
    return (x[0] * y[0] + 2 * x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def scale(n, x):
    return (n * x[0], n * x[1])


def sign(x):
    a, b = x
    if a * b >= 0:
        return (a + b > 0) - (a + b < 0)
    delta = a * a - 2 * b * b
    return ((delta > 0) - (delta < 0)) * ((a > 0) - (a < 0))


ONE = (1, 0)
ZERO = (0, 0)
PARAMETERS = (
    ('3/5', 5, (3, 0)),
    ('3/4', 4, (3, 0)),
    ('4*sqrt(2)-5', 1, (-5, 4)),
)


def half_coefficients(q, p, m, r):
    """Yield q^n [z^n] P, n through floor((2m+r)/2); c=p/q."""
    # Differentiate F(z)=P(qz). Its log derivative has denominator
    # D=(1+qz)(1-2pz+q^2 z^2) and numerator N.
    d1 = add(scale(q, ONE), scale(-2, p))
    d2 = scale(q, d1)
    d3 = (q**3, 0)
    n0 = add((r*q, 0), scale(-2*m, p))
    n1 = scale(2*q, add((m*q, 0), scale(-m-r, p)))
    n2 = scale(r+2*m, d3)
    a, b, c = ONE, ZERO, ZERO
    yield a
    for n in range(1, (2*m+r)//2+1):
        s = add(mul(add(n0, scale(1-n, d1)), a),
                mul(add(n1, scale(2-n, d2)), b))
        s = add(s, mul(add(n2, scale(3-n, d3)), c))
        assert s[0] % n == 0 and s[1] % n == 0
        a, b, c = (s[0]//n, s[1]//n), a, b
        yield a


def accepts(q, p, m, r):
    return all(sign(x) >= 0 for x in half_coefficients(q, p, m, r))


def threshold(q, p, m):
    # The admissible powers form an upper interval by multiplication by 1+z.
    lo, hi = -1, 1
    while not accepts(q, p, m, hi):
        lo, hi = hi, 2*hi
    while hi-lo > 1:
        mid = (lo+hi)//2
        if accepts(q, p, m, mid):
            hi = mid
        else:
            lo = mid
    return hi


def direct_coeff(q, p, m, r, n):
    """Independent trinomial expansion of [z^n](1+qz)^r Q(qz)^m."""
    total = ZERO
    for linear in range(m+1):
        power = ONE
        for _ in range(linear):
            power = mul(power, scale(-2, p))
        for quadratic in range(m-linear+1):
            j = n-linear-2*quadratic
            if 0 <= j <= r:
                ways = comb(m, linear)*comb(m-linear, quadratic)*comb(r, j)
                total = add(total, scale(ways*q**(j+2*quadratic), power))
    return total


def main():
    for _, q, p in PARAMETERS:
        for m, r in product(range(1, 6), range(11)):
            for n, x in enumerate(half_coefficients(q, p, m, r)):
                assert x == direct_coeff(q, p, m, r, n)
    print('Exact recurrence and direct expansion agree for all three parameters,')
    print('1 <= m <= 5, 0 <= r <= 10, and all lower-half coefficients.')
    rows = (1, 2, 5, 10, 20, 40, 80)
    print('\nm   R_m(3/5)   R_m(3/4)   R_m(4*sqrt(2)-5)')
    for m in rows:
        vals = [threshold(q, p, m) for _, q, p in PARAMETERS]
        print(f'{m:2}  {vals[0]:9}  {vals[1]:9}  {vals[2]:19}')
    _, q, p = PARAMETERS[-1]
    print('\nSpecial parameter, all m=1,...,150. Counts by R_m-2m:')
    by_shift = {}
    for m in range(1, 151):
        # Test the proposed threshold first. If either test fails, compute
        # the actual minimum by bracketing and binary search.
        candidate = 2*m+2
        if accepts(q,p,m,candidate) and not accepts(q,p,m,candidate-1):
            r = candidate
        else:
            r = threshold(q,p,m)
        by_shift.setdefault(r-2*m, []).append(m)
    for shift, values in sorted(by_shift.items()):
        print(f'shift {shift}: {len(values)} instances', end='')
        if len(values) < 40:
            print(f' at m = {values}')
        else:
            print(f' (first m={values[0]}, last m={values[-1]})')


if __name__ == '__main__':
    main()

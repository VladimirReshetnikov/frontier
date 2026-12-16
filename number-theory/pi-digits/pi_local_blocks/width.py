#!/usr/bin/env python3
"""Compute the multiplier width in Sections 4.4 and 5.3, using exact rationals.

Example: python3 width.py 128 --base 2
The output is a choice of M. Finite N can be much smaller than the
asymptotic regime. Acceptance certifies only the displayed bound on D.
"""
import argparse
from fractions import Fraction as F
from math import isqrt


def atan_reciprocal(a, scale):
    """Return a partial sum with error bounded by 1/(32*scale)."""
    power, j, total, sign = a, 0, F(0), 1
    while power * (2*j+1) < 32*scale:
        total += F(sign, power * (2*j+1))
        sign = -sign
        power *= a*a
        j += 1
    return total


def approx_pi(base, n, m):
    """Rational approximation with error strictly below base**(-n-4*m)."""
    scale = base**(n+4*m)
    x = 16*atan_reciprocal(5, scale) - 4*atan_reciprocal(239, scale)
    # Round to avoid carrying the Taylor denominators through all tests.
    # Error less than (20/32 + 1/4)/scale by nearest-integer rounding.
    return F(round(2*scale*x), 2*scale)


def best_product(numer, denom, cap):
    """min q*||q*numer/denom|| for 1 <= q <= cap, by convergents."""
    a, b = numer % denom, denom
    prev, q = 1, 0
    best = denom
    while b:
        partial, rem = divmod(a,b)
        prev, q = q, partial*q+prev
        if q > cap:
            break
        y = (q*numer) % denom
        best = min(best, q*min(y, denom-y))
        if not best:
            break
        a,b = b,rem
    return F(best,denom)


def minimum_proxy(base, n, m):
    """z(N,M) of Lemma 4.5. The error is at most base**(-2*m)."""
    if base < 2 or not (1 <= m <= n):
        raise ValueError('Need base >= 2 and 1 <= M <= N')
    x = approx_pi(base, n, m)
    a, d = x.numerator, x.denominator
    cap = base**m
    best = F(1)
    for _ in range(n+1):
        best = min(best, best_product(a,d,cap))
        a = (base*a) % d
    return best


def select(base, size, concatenate=False):
    if base < 2 or size < 1:
        raise ValueError('Need base >= 2 and positive size')
    highest = size if concatenate else isqrt(size)
    for t in range(highest, 0, -1):
        n, m = (size*t, size) if concatenate else (size, (size+t-1)//t)
        u = (m+t-1)//t
        z = minimum_proxy(base,n,m)
        if z*base**u >= 2:
            return n,m,t,u
    return size,size,1,None


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('size', type=int, help='N by default, or m in concatenation mode')
    p.add_argument('--base', type=int, default=2)
    p.add_argument('--concatenate', action='store_true',
                   help='Select n_m for the concatenation variant')
    a = p.parse_args()
    n,m,t,u = select(a.base,a.size,a.concatenate)
    print(f'b={a.base} N={n} M={m} t={t}')
    print(f'D(N,M) <= {u}' if u is not None else 'Fallback t=1. No bound certified.')


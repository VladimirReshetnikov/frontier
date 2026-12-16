#!/usr/bin/env python3
"""Exact independent cyclotomic-coordinate check of first-disagreement formula.
No floating-point arithmetic or third-party dependencies. Enumerate all primitive
character orbits with first coordinate a unit, normalised to 1. Other orbits
are unchanged by the perturbation.
"""
from math import comb
from functools import lru_cache


def vp(x, p):
    if x == 0:
        raise ValueError('valuation of zero')
    v = 0
    while x % p == 0:
        x //= p
        v += 1
    return v


def predicted(p, k):
    t = p**k
    if p == 2:
        return 8*t*t-26*t+24
    if p == 3:
        return 16*t-8
    R = 2 if p % 3 == 1 else 0
    return -4*((p-3-R)*t+2-R)


def shell_difference(p, k):
    """Compute S_{k+1}(perturbed) - S_{k+1}(base)."""
    t = p**k
    N = p*t
    e = (p-1)*t
    m = max(p, 4)

    @lru_cache(None)
    def low_power(j):
        return tuple(comb(j,i) if i <= j else 0 for i in range(e))

    @lru_cache(None)
    def power(j):
        j %= N
        if j < e:
            return low_power(j)
        r = j-e
        return tuple(-sum(low_power(r+a*t)[i] for a in range(p-1))
                     for i in range(e))

    def add(*vectors):
        return tuple(map(sum, zip(*vectors)))

    def scale(a, v):
        return tuple(a*x for x in v)

    def order(v):
        return min(e*vp(c,p)+j for j,c in enumerate(v) if c)

    @lru_cache(None)
    def L(j):
        j %= N
        return add(scale(2,power(0)),scale(-1,power(j)),scale(-1,power(-j)))

    base = scale(m-2,L(1))
    perturb = add(scale(m-3,L(1)),L(1+t))
    values = [L(j) for j in range(N)]
    diff=0
    for A in values:
        f0 = add(base,A)
        f1 = add(perturb,A)
        for B in values:
            diff += order(add(f1,B))-order(add(f0,B))
    return diff


def main():
    print('p k   exact_delta   formula_delta')
    for p,k in [(2,3),(2,4),(2,5),(3,1),(3,2),(3,3),
                (5,1),(5,2),(7,1),(11,1),(13,1)]:
        actual=shell_difference(p,k)
        expected=predicted(p,k)
        print(f'{p:2d} {k:1d} {actual:12d} {expected:15d}',flush=True)
        assert actual == expected, (p,k,actual,expected)
    print('All exact checks passed.')

if __name__=='__main__':
    main()

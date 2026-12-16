#!/usr/bin/env python3
"""Exact restriction checks for the characteristic-three witnesses (2 <= f <= 12).

Torus restrictions are encoded as a regular multiplicity and a signed list
of extra weights, allowing large fields without enumerating their elements.
No third-party packages are needed.
"""
from fractions import Fraction as F
from math import gcd, isqrt


def make_data(f):
    q = 3 ** f
    a = (q - 1) // 2
    b = a + 1
    if f == 2:
        return 12, (2, {0: 2, 1: 1, -1: 1}), (3, {0: -3}), [F(3)], 0
    if f == 3:
        n = {0: -2, b // 2: 2, 1: -1, -1: -1, 2: 1, -2: 1}
        return 28, (2, {0: 2}), (2, n), [F(1)], 0
    if f % 2:
        n = {0: -1, b // 2: 1, 2: 1, -2: 1}
        return b + 2, (1, {0: 1, 1: 1, -1: 1}), (1, n), [F(5, 2)], isqrt(q // 3)
    x = isqrt(q)
    s = {0: 1, a // 2: 1, 1: 1, -1: 1}
    return a + 4, (1, s), (1, {0: -1, 1: 2, -1: 2}), [F(7 - x, 2), F(7 + x, 2)], 0


def nonnegative_integer(v):
    v = F(v)
    assert v >= 0 and v.denominator == 1, v


def check(f):
    q = 3 ** f
    a = (q - 1) // 2
    b = a + 1
    d, split, nonsplit, unip, imbalance = make_data(f)
    assert d % 4 == 0

    def ambient(t):
        return (a, split) if a % t == 0 else (b, nonsplit)

    def weights(t, target):
        size, (reg, extra) = ambient(t)
        assert size % t == 0
        return reg * (size // t) + sum(n for i, n in extra.items() if i % t == target)

    def mean_trace(t):
        # Only used at orders 2,4,5. Average primitive roots exactly.
        _, (_, extra) = ambient(t)
        mean = F(0)
        for i, n in extra.items():
            m = t // gcd(t, i)
            mean += n * {1: F(1), 2: F(-1), 4: F(0), 5: F(-1, 4)}[m]
        return mean

    assert weights(b, 0) == 0 and mean_trace(2) == 0
    for t, (reg, extra) in [(a, split), (b, nonsplit)]:
        assert reg * t + sum(extra.values()) == d
        for weight in {i % t for i in extra}:
            assert weights(t, weight) >= 0
            assert weights(t, weight) == weights(t, -weight % t)
        assert weights(t, 0) % 2 == 0
        if t % 2 == 0:
            assert weights(t, t // 2) % 2 == 0

    for x in unip:
        k = d // 4
        trivial = (k + 2 * x) / 3
        for mult in [trivial, (k - trivial + imbalance) / 2,
                     (k - trivial - imbalance) / 2]:
            nonnegative_integer(mult)
        if q % 8 in (1, 7):
            for sign in [-1, 1]:
                nonnegative_integer((d + 8 * x + sign * 6 * mean_trace(4)) / 24)
        if q % 5 in (0, 1, 4):
            nonnegative_integer((d + 20 * x + 24 * mean_trace(5)) / 60)

    for e in range(1, f + 1):
        if f % e or e == 1:  # PSL(2,3) and PGL(2,3) were tested as A4,S4.
            continue
        r = 3 ** e
        j = f // e
        # For odd extension degree the host classes are equally frequent.
        means = [sum(unip, F(0)) / len(unip)] if j % 2 else unip
        for delta in ([2, 1] if j % 2 == 0 else [2]):
            for sign in ([False, True] if delta == 1 else [False]):
                for x in means:
                    total = d + (r*r - 1) * x
                    for t, count in [((r-1)//delta, r*(r+1)//2),
                                     ((r+1)//delta, r*(r-1)//2)]:
                        numer = t * weights(t, t//2 if sign else 0) - d
                        total += count * numer
                    value = total / (r * (r*r - 1) // delta)
                    nonnegative_integer(value)
                    if e == f:
                        assert value == 0
    return q, d


if __name__ == '__main__':
    print('q         minimum positive invisible degree')
    for exponent in range(2, 13):
        q, degree = check(exponent)
        print(f'{q:<10}{degree}')

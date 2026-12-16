#!/usr/bin/env python3
"""Exact algebraic checks accompanying pi_hierarchical_digits.tex.

Standard library only. These checks certify polynomial identities and the
stated rational margin bound, not the geometric or analytic proof.
"""
from fractions import Fraction as Q
import json


def clean(p):
    p = list(map(Q, p))
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p


def add(*ps):
    out = [Q(0)] * max(map(len, ps))
    for p in ps:
        for i, c in enumerate(p):
            out[i] += c
    return clean(out)


def scale(p, c):
    return clean([c*x for x in p])


def mul(*ps):
    out = [Q(1)]
    for p in ps:
        nxt = [Q(0)] * (len(out) + len(p) - 1)
        for i, x in enumerate(out):
            for j, y in enumerate(p):
                nxt[i+j] += x*y
        out = clean(nxt)
    return out


def main():
    # Common-denominator check for the four-term BBP rational function.
    ds = [[1, 8], [4, 8], [5, 8], [6, 8]]
    weights = [4, -2, -1, -1]
    numerator = add(*[
        scale(mul(*(d for j, d in enumerate(ds) if j != i)), weights[i])
        for i in range(4)
    ])
    positive_numerator = [47, 151, 120]
    positive_denominator = mul([1, 2], [3, 4], [1, 8], [5, 8])
    assert mul(numerator, positive_denominator) == mul(
        positive_numerator, mul(*ds))

    # (2+a)x - (1+a)x^2 - 1 = a^2(1-a)/4.
    x = [1, Q(-1, 2)]
    A = [1, Q(-1, 2), Q(-1, 32)]
    identity = add(mul([2, 1], x), scale(mul([1, 1], x, x), -1), [-1])
    assert identity == [Q(0), Q(0), Q(1, 4), Q(-1, 4)]

    # Worst case lambda=2, delta/lambda=a^2/512.
    # This is (g/lambda-a^2/8)/a^2.
    margin_polynomial = add(
        [Q(1, 4), Q(-1, 4)],
        scale([2, 1], Q(-1, 32)),
        scale(mul([2, 1], A), Q(-1, 512)),
        [Q(-1, 512) - Q(1, 8)],
    )
    assert margin_polynomial == [Q(29, 512), Q(-9, 32),
                                 Q(9, 8192), Q(1, 16384)]
    # The last two terms are nonnegative; a <= 1/8.
    certified_lower_bound = margin_polynomial[0] + margin_polynomial[1]/8
    assert certified_lower_bound == Q(11, 512) > 0

    samples = 0
    for j in range(13):
        eps = Q(1, 8 * 2**j)
        for lam in [Q(1), Q(5, 4), Q(3, 2), Q(7, 4), Q(2)]:
            a = eps/lam
            xx = 1-a/2
            theta = xx*xx
            aa = xx-a*a/32
            bb = xx-a*a/64
            eta = a*a/512
            delta = eps*eps/1024
            g = (2*lam+eps)*aa*(1-eta)-(lam+eps)*theta-lam-delta
            assert theta < aa < bb < xx < 1
            assert g > lam*a*a/8
            assert delta/lam <= a*a/512
            samples += 1

    print(json.dumps({
        'scope': 'Exact finite algebra only; no verification of geometry or asymptotics',
        'bbp_rational_identity': True,
        'quadratic_margin_identity': True,
        'worst_case_margin_polynomial_coefficients': list(map(str, margin_polynomial)),
        'certified_margin_above_a_squared_over_8': str(certified_lower_bound),
        'margin_range': '0 < a <= 1/8 and 1 <= lambda <= 2',
        'exact_rational_parameter_samples': samples,
    }, indent=2))


if __name__ == '__main__':
    main()

#!/usr/bin/env python3
"""Exact finite arithmetic checks and illustrative floating-point samples.

The infinite construction, convergence and sharpness are proved in the paper.
This script is only a check of constants and a numerical illustration.
No external packages are required.
"""
from fractions import Fraction as F
from math import comb, sin, exp, pi
import cmath


def coefficients(n):
    """Coefficients of P_n in z=e^{iu}, starting at z**n."""
    a = [0] * (n + 1)
    for k in range(n + 1):
        b = comb(n + k - 1, k)
        for j in range(k + 1):
            a[j] += b * comb(k, j) * (-1)**j
    return a


def sinc(x):
    return sin(x) / x if x else 1.0


def q(n, u):
    z = cmath.exp(1j * u)
    w = 1 - z
    return (z**n * sum(comb(n+k-1, k) * w**k for k in range(n+1))).real * sinc(u/8)**2


def main():
    # Sine bound and the worst possible truncated-series error at n=1.
    assert F(5, 6) * (1 - F(1, 6*64**2))**2 > F(3, 4)
    # Derivation of interference factor: sum_{n>=1} n^2 2^{-n}=6.
    assert F(4, 3) * 8**2 * 2**2 * 6 == 2048
    for n in range(1, 101):
        a = coefficients(n)
        assert sum(a) == 1
        assert sum(abs(x) for x in a) <= sum(comb(n+k-1, k)*2**k for k in range(n+1))
        assert sum(comb(n+k-1, k)*2**k for k in range(n+1)) <= F(4, 3)*8**n
        assert 2**n * F(1, 4)**(n+1)/F(3, 4) == F(1, 3*2**n)
        T = 256**n
        assert F(n, 8) <= F(T, 4)
        # Whole infinite sum, bounded using the proven geometric-series estimate.
        assert F(3, 4*16**n) - F(2048, T*T) > F(1, T)
    print('PASS: exact rational/integer constant checks for n=1,...,100')
    print('PASS: explicit example lower bound > 1/T on each of the first 100 plateaus')
    print('Floating-point illustration (not a rigorous continuum check):')
    for n in [1, 2, 4, 8, 16, 32]:
        vals = [q(n, k/800) for k in range(-100, 101)]
        assert min(vals) > 0.75
        print(f'  n={n:2d}: minimum sampled Q_n on [-1/8,1/8] = {min(vals):.12f}')
    print('All finite checks passed. See the paper for the analytic proof.')


if __name__ == '__main__':
    main()

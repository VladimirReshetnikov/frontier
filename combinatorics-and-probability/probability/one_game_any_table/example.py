"""Independent quadrature for the phase-loop examples in the paper.

Run with Python 3, numpy and scipy:
    python example.py

Three independent checks:
1. Compute the odds for a concrete eight-faced die by exact convolution.
2. Interpolate repeated gaps over the rationals, forcing the zero-opponent
   comparison to be even. The interpolation gives a polynomial before the
   small common scale needed to realize the coefficients as a probability law.
3. Invert a single perturbed clock and integrate sin(d*theta) in the original
   log-frequency coordinate. These coefficients check one component of the
   construction. Full-game probabilities also include the radii, conjugate
   bands and interpolation coefficients. The displayed integrals alone are
   not probability margins.
"""

from collections import Counter
from fractions import Fraction
from math import pi

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import expit


DELTA = 0.01


# Ordered pairs list winner first. Differences of the four roll counts are
# distinct, so the six prescriptions below have different Fourier modes.
WINNERS = ((1, 2), (2, 4), (4, 8), (8, 1), (4, 1), (2, 8))
SIGNS = {abs(m - n): (1 if m > n else -1) for m, n in WINNERS}


def tournament(n):
    return SIGNS.get(n, 0)


def only_seven(n):
    return int(n == 7)


def theta(v):
    # Only open-interval quadrature points enter, but bisection may round to
    # an endpoint. The logistic has its correct limiting value there.
    with np.errstate(divide='ignore'):
        return (2 * pi) * expit(1 / (1 - v) - 1 / v)


def quadrature(sign, max_n=12, cutoff=52, panels=32, order=16):
    nodes, weights = leggauss(order)
    u = ((np.arange(panels)[:, None] + (nodes + 1) / 2) / panels).ravel()
    weights = np.tile(weights, panels) / (2 * panels)
    frequencies = np.arange(1, cutoff + 1)
    coefficients = np.array(
        [DELTA * 2.0**(-int(k)) * sign(int(k)) / int(k) for k in frequencies]
    )
    # Beyond K, |u_infinite - u_K| <= 2*DELTA*2**(-K)/(K+1).
    lo, hi = np.zeros_like(u), np.ones_like(u)
    for _ in range(56):
        mid = (lo + hi) / 2
        angle = theta(mid)
        # 2*sin(x/2)^2 evaluates 1-cos(x) accurately even near zero.
        modes = np.sin(np.outer(angle, frequencies) / 2)
        clock = mid + np.sum(2 * coefficients * modes**2, axis=1)
        below = clock < u
        lo, hi = np.where(below, mid, lo), np.where(below, hi, mid)
    angles = theta((lo + hi) / 2)
    return np.array(
        [np.dot(weights, np.sin(n * angles)) / pi for n in range(1, max_n + 1)]
    )


def exact_dice_example():
    # Five faces show -9, one shows -1, and two show 23.
    # All labels coincide modulo 8 and their sum is zero.
    single = Counter((-9, -9, -9, -9, -9, -1, 23, 23))
    distributions = {1: single}
    for n in (2, 4, 8):
        half = distributions[n // 2]
        counts = Counter()
        for a, weight_a in half.items():
            for b, weight_b in half.items():
                counts[a + b] += weight_a * weight_b
        distributions[n] = counts
    print('Exact finite die for the same tournament: (-9,-9,-9,-9,-9,-1,23,23)')
    print(' winner   loser   win probability')
    for m, n in WINNERS:
        left, right = distributions[m], distributions[n]
        assert left.keys().isdisjoint(right.keys())
        favorable = sum(wa * wb for a, wa in left.items()
                        for b, wb in right.items() if a > b)
        probability = Fraction(favorable, 8 ** (m + n))
        assert probability > Fraction(1, 2)
        print(f'{m:5} {n:7}   {str(probability):21} {float(probability):.6f}')


def interpolation_example():
    # For fixed d=1 the roll count pairs (1,0), (2,1), (3,2), (4,3)
    # give distinct z=2^(-(m+n)). Adjoin z=0 so P has no constant term.
    counts = ((1, 0), (2, 1), (3, 2), (4, 3))
    points = [(Fraction(0), 0)]
    points.extend((Fraction(1, 2**(m+n)), value)
                  for (m, n), value in zip(counts, (0, 1, -1, 1)))

    polynomial = [Fraction(0)] * len(points)  # ascending powers of z
    for i, (x_i, y_i) in enumerate(points):
        basis = [Fraction(y_i)]
        for j, (x_j, _) in enumerate(points):
            if i != j:
                # Multiply by (z-x_j)/(x_i-x_j).
                product = [Fraction(0)] * (len(basis) + 1)
                for k, value in enumerate(basis):
                    product[k] -= x_j * value
                    product[k + 1] += value
                basis = [c / (x_i - x_j) for c in product]
        polynomial = [a + b for a, b in zip(polynomial, basis)]
    assert polynomial[0] == 0
    print('Exact interpolation for repeated gap d=1, with P(0)=0')
    print('Ascending coefficients:', ', '.join(str(c) for c in polynomial))
    print(' m  n     z         P(z)    reflected-band factor')
    for (m, n), (z, target) in zip(counts, points[1:]):
        value = sum(c * z**k for k, c in enumerate(polynomial))
        assert value == target
        factor = 1 - Fraction(1, 16**(m+n))
        assert factor > 0
        print(f'{m:2} {n:2}   {str(z):7}   {str(value):4}    {factor}')
    print('Additional positive scale factors preserve the displayed signs.')


def main():
    exact_dice_example()
    print()
    interpolation_example()
    print()
    ns = range(1, 13)
    coefficients = []
    for sign in (tournament, only_seven):
        coarse = quadrature(sign, panels=24)
        fine = quadrature(sign, panels=48)
        expected = np.array([DELTA * 2.0**(-d) * sign(d) for d in ns])
        assert max(abs(fine - expected)) < 2e-13, 'Quadrature missed the target.'
        assert max(abs(fine - coarse)) < 2e-13, 'Quadrature did not converge.'
        coefficients.append(fine)

    print('Unit test for a single loop: integral of sin(d*theta(u)) du / pi')
    print('               four-player signs             only mode d=7')
    print(' d      quadrature    exact target      quadrature     exact target')
    for d in ns:
        target_cycle = DELTA * 2.0**(-d) * tournament(d)
        target_seven = DELTA * 2.0**(-d) * only_seven(d)
        print(f'{d:2}    {coefficients[0][d-1]: .5e}  {target_cycle: .5e}'
              f'    {coefficients[1][d-1]: .5e}  {target_seven: .5e}')


if __name__ == '__main__':
    main()

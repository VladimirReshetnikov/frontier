#!/usr/bin/env python3
"""Exact rational certificates for the directional/tilted-star bound.

The numerical comparisons are proved by Fraction arithmetic.  The analytic
geometric lemmas are in the paper; this script does not formalize them.
Run with Python 3, without third-party packages.
"""
from fractions import Fraction as Q
from decimal import Decimal, localcontext


def require(test, label):
    if not test:
        raise ArithmeticError(f"failed: {label}")


def dec(x, places=12):
    with localcontext() as ctx:
        ctx.prec = 70
        return f"{Decimal(x.numerator)/Decimal(x.denominator):.{places}f}"


TARGET = Q('3.0691')
GAMMA = Q(2, 25)
# Entries are (lower endpoint, upper endpoint, eta, theta, c2, b).
# The decimal strings are exact terminating rational numbers.
BINS = [
    tuple(map(Q, ('3', '3.068', '.5629', '.9669', '1.81', '4.6218'))),
    tuple(map(Q, ('3.068', '3.0691', '.56214', '.96641', '1.79', '4.62153'))),
]


def check_bin(row):
    lo, R, eta, theta, c2, b = row
    k = 3 / R
    beta = 3 * (theta - eta) / theta
    c = 2 * beta / 3 - eta
    lam = eta + 2 * beta / 3 - 1
    ell = lambda m: eta + beta * (m-Q(2, 3))
    F = lambda L: L * (lam*b-c*L)
    require(3 <= lo <= R <= TARGET, 'valid L interval')
    require(0 < eta < theta < 1 and c2 > 0 and b > 0, 'parameter signs')
    require(0 < beta < 3 and c > 0 and lam > 0, 'support coefficients')
    require(ell(Q(2,3)) == eta and ell((2+theta)/3) == theta,
            'line interpolation')
    require(1+ell(Q(1,3)) > 0 and eta+c2 > 0, 'cubed terms positive')
    star_arg = ((b+3)*(1-2*GAMMA)+3*GAMMA*(R-1))/2
    require(star_arg > 0, 'cubed star threshold positive')
    margins = {
        'direction m=1/3': 2*k**3 - (1+ell(Q(1,3)))**3,
        'direction m=2/3': k**3*c2*(1+c2)**2 - (eta+c2)**3,
        'direction m=(2+theta)/3': k**3-theta**2,
        'tilted-star cubic': 54*(1-3*GAMMA)-star_arg**3,
        'F(lower)-target': F(lo)-TARGET,
        'F(upper)-target': F(R)-TARGET,
    }
    print(f'L in [{lo}, {R}]')
    print(f'  eta={eta}; theta={theta}; c2={c2}; b={b}')
    for name, x in [('beta', beta), ('c', c), ('lambda', lam)]:
        print(f'  {name}={x} ({dec(x)})')
    for label, margin in margins.items():
        require(margin > 0, label)
        print(f'  {label}: {margin} > 0 ({dec(margin)})')
    print(f'  endpoint F values: {dec(F(lo))}, {dec(F(R))}')
    print()


def main():
    require(0 <= GAMMA < Q(1,3), 'tilt admissible')
    require(BINS[0][0] == 3 and BINS[-1][1] == TARGET, 'interval coverage')
    require(all(a[1] == b[0] for a,b in zip(BINS,BINS[1:])), 'no gaps')
    for row in BINS:
        check_bin(row)
    lower = Q(9, 2)
    old_a = Q(112499, 12500)
    old_b = Q(90000, 10097)
    upper = 27/TARGET
    simple = 27/BINS[0][1]
    require(lower < upper < simple < old_b < old_a < 9, 'strict improvement')
    require(upper == Q(270000,30691), 'stated endpoint')
    # L=3 corollary: gamma=1/12, B >= (12/5)cuberoot(81/2)-18/5.
    # A rational lower bound suffices to certify the displayed simpler <5.817.
    b_sym = Q('4.6419')
    require(((5*b_sym+18)/12)**3 < Q(81,2), 'symmetric lower bound')
    require(27/b_sym < Q('5.817'), 'symmetric decimal upper bound')
    print(f'Simple endpoint: {simple} ({dec(simple)})')
    print(f'New endpoint: {upper} ({dec(upper)})')
    print(f'New interval width: {dec(upper-lower)}')
    print(f'Improvement over stronger supplied report: {dec(old_b-upper)}')
    print(f'Width reduction (%): {dec(100*(old_b-upper)/(old_b-lower),6)}')
    print('All exact comparisons PASSED.')


if __name__ == '__main__':
    main()

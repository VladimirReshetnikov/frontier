"""Certify an explicit negative 6 x 6 quadratic form for conductor 53.

All polynomial and integration bounds use integers and fractions. For exp,
Decimal specifies a correctly rounded result in round-half-even mode; adjoining
one neighboring decimal on each side gives a rigorous enclosure.
"""

from decimal import Context, Decimal, ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction
from math import prod

from verify_conductor_53 import atan_bracket, chi


LOW = Context(prec=50, rounding=ROUND_FLOOR)
HIGH = Context(prec=50, rounding=ROUND_CEILING)
NEAR = Context(prec=50)
UNIT = 10**30
DEC_UNIT = Decimal(UNIT)
D53 = Decimal(53)
PI_LO = Decimal('3.14159265358979323846')
PI_HI = Decimal('3.14159265358979323847')
FACTORS = [(3, 4), (2, 1), (7, 2), (11, 2), (10, 1)]


def floor_unit(x):
    return int(LOW.multiply(x, DEC_UNIT).to_integral_value(rounding=ROUND_FLOOR))


def ceil_unit(x):
    return int(HIGH.multiply(x, DEC_UNIT).to_integral_value(rounding=ROUND_CEILING))


def up_prod(x, y):
    return (x*y + UNIT - 1) // UNIT


def theta_subsums(j, steps):
    # Choose a terminating grid, so t, 2t, t/2 are exact decimals.
    t = Decimal(j) / Decimal(steps)
    v = NEAR.exp(2*t)
    b_lo = LOW.divide(LOW.multiply(PI_LO, v.next_minus(NEAR)), D53)
    b_hi = HIGH.divide(HIGH.multiply(PI_HI, v.next_plus(NEAR)), D53)
    y_lo = floor_unit(NEAR.exp(b_hi.copy_negate()).next_minus(NEAR))
    y_hi = ceil_unit(NEAR.exp(b_lo.copy_negate()).next_plus(NEAR))
    y2_lo = y_lo*y_lo // UNIT
    y2_hi = up_prod(y_hi, y_hi)
    factor_lo, factor_hi = y_lo, y_hi
    term_lo = term_hi = UNIT
    pos_hi = neg_lo = 0
    for n in range(1, 25):
        term_lo = term_lo*factor_lo // UNIT
        term_hi = up_prod(term_hi, factor_hi)
        if chi(n) > 0:
            pos_hi += term_hi
        elif chi(n) < 0:
            neg_lo += term_lo
        factor_lo = factor_lo * y2_lo // UNIT
        factor_hi = up_prod(factor_hi, y2_hi)
    e = NEAR.exp(t/2)
    return pos_hi, neg_lo, floor_unit(e.next_minus(NEAR)), ceil_unit(e.next_plus(NEAR))


def main():
    a, b = atan_bracket(Fraction(1, 5))
    c, d = atan_bracket(Fraction(1, 239))
    assert Fraction(PI_LO) < 16*a - 4*d and 16*b - 4*c < Fraction(PI_HI)

    # y <= exp(-pi/53) < 0.945; first omitted exponent is 25^2.
    y_cap = Fraction(945, 1000)
    assert 1 + Fraction(PI_LO)/53 > 1/y_cap
    tail = y_cap**625/(1-y_cap**51)
    tail_hi = -((-tail.numerator * UNIT)//tail.denominator)
    steps = 5000
    denominator = prod(u*steps**2 for u, _ in FACTORS)**2
    total = 0
    left = theta_subsums(0, steps)
    for j in range(4*steps):
        right = theta_subsums(j + 1, steps)
        # Each positive and absolute negative subsum decreases with t.
        k_hi = left[0] - right[1] + tail_hi
        hi_num = lo_num = 1
        for u, v in FACTORS:
            a = u*steps**2 - v*j*j
            b = u*steps**2 - v*(j+1)**2
            hi_num *= max(abs(a), abs(b))
            lo_num *= 0 if b <= 0 <= a else min(abs(a), abs(b))
        if k_hi >= 0:
            total += k_hi * right[3] * hi_num**2
        else:
            total += k_hi * left[2] * lo_num**2
        left = right
    finite_upper = Fraction(4*total, UNIT**2 * denominator * steps)

    # t>=4: |P(t^2)| <= (1 + (4/3)t^2)^5 <= exp(5t), since
    # the inequality holds at t=4 and exp(t)/(1+(4/3)t^2) increases for t>=4.
    # The theta sum is bounded by 2 exp(-B(t)). Here B(t)>=145(1+2(t-4))
    # since pi/53>1/20 and exp(8)>2900. Hence the tail is at most
    # 8 exp(42-145)/(290-10.5) < 1e-40.
    assert NEAR.exp(Decimal(8)).next_minus(NEAR) > 2900
    assert Fraction(PI_LO)/53 > Fraction(1,20)
    assert NEAR.exp(Decimal(4)).next_minus(NEAR) > 23
    assert NEAR.exp(Decimal(-103)).next_plus(NEAR) < Decimal('1e-40')
    bound = finite_upper + Fraction(1, 10**40)
    assert bound < -Fraction(3, 1000)
    print("For P(x) = (1-4x/3)(1-x/2)(1-2x/7)(1-2x/11)(1-x/10),")
    print("the quadratic form of H_(0,5) is strictly below -0.003.")
    print("Finite-interval upper bound rounded upward to millionths:",
          -((-finite_upper.numerator*10**6)//finite_upper.denominator), "/ 1000000")


if __name__ == '__main__':
    main()

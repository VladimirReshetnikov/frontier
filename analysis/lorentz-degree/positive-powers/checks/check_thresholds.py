#!/usr/bin/env python3
"""Exact integer tests for binomial compensation of a quadratic power.

Run with Python 3.11+ and its standard library. Output is tab-separated.
"""
from decimal import Decimal, ROUND_CEILING, localcontext
from fractions import Fraction
from math import ceil


def coefficients(m, r, p, q, stop):
    """Yield coefficients through z**stop of (1+z)^r (q-2pz+qz²)^m."""
    # D F' = N F with D = (1+z)(q-2pz+qz²).
    denominator = [q, q - 2*p, q - 2*p, q]
    numerator = [r*q - 2*m*p, 2*m*(q-p) - 2*r*p, (r+2*m)*q]
    last = [q**m, 0, 0]
    yield last[0]
    for k in range(stop):
        total = sum((numerator[j] - (k-j)*denominator[j+1]) * last[j]
                    for j in range(3))
        value, remainder = divmod(total, q*(k+1))
        if remainder:
            raise ArithmeticError("coefficient recurrence lost integrality")
        yield value
        last = [value, last[0], last[1]]


def first_negative(m, r, p, q):
    # Palindromicity makes this an exhaustive sign test.
    half = (r + 2*m)//2
    return next((j for j, value in enumerate(coefficients(m, r, p, q, half))
                 if value < 0), None)


def minimum(m, c):
    p, q = c.numerator, c.denominator
    # The first coefficient excludes r < 2mc. The exact one-factor
    # threshold gives an admissible upper bound by taking m-th powers.
    low = ceil(2*m*c) - 1
    high = m * (2*ceil(1/(1-c)) - 3)
    while low + 1 < high:
        middle = (low + high)//2
        if first_negative(m, middle, p, q) is None:
            high = middle
        else:
            low = middle
    witness = first_negative(m, high-1, p, q)
    assert witness is not None and first_negative(m, high, p, q) is None
    return high, witness


def direct_coefficients(m, r, p, q):
    result = [1]
    for factor in [[q, -2*p, q]]*m + [[1, 1]]*r:
        new = [0]*(len(result) + len(factor) - 1)
        for i, a in enumerate(result):
            for j, b in enumerate(factor):
                new[i+j] += a*b
        result = new
    return result


def self_test():
    for p, q in [(1, 4), (1, 2), (3, 5), (3, 4), (9, 10)]:
        for m in range(1, 7):
            for r in range(18):
                expected = direct_coefficients(m, r, p, q)
                actual = list(coefficients(m, r, p, q, len(expected)-1))
                assert expected == actual
    for c, row in [
        (Fraction(3, 5), [3, 5, 10, 17, 33]),
        (Fraction(3, 4), [5, 9, 19, 35, 67]),
        (Fraction(9, 10), [17, 27, 57, 106, 206]),
    ]:
        assert [minimum(m, c)[0] for m in (1, 2, 5, 10, 20)] == row


def constants(c):
    c = Decimal(c.numerator)/Decimal(c.denominator)
    def log_g(a):
        return (((1+c)/((1+a)*(1-c))).ln() +
                a * (a*(1+c)/(2*(1+a))).ln())
    left, right = c, Decimal(2)
    while log_g(right) > 0:
        right *= 2
    for _ in range(180):
        middle = (left + right)/2
        if log_g(middle) > 0:
            left = middle
        else:
            right = middle
    a = (left + right)/2
    s = (2 + a*(1-c))/(2*(1+a))
    return 2*a, a + Decimal(2).ln()/(-(1-s).ln())


def main():
    self_test()
    print("c\tm\tR_exact\tnegative_index_at_R_minus_1\ttau\tH\tR_minus_tau_m\tceil_tau_m_plus_H\tR_minus_ceiling")
    for c in (Fraction(3, 5), Fraction(3, 4), Fraction(9, 10)):
        tau, h = constants(c)
        for m in (1, 10, 20, 50, 100, 200):
            threshold, witness = minimum(m, c)
            prediction = int((tau*m+h).to_integral_value(rounding=ROUND_CEILING))
            print(c, m, threshold, witness, f"{tau:.10f}", f"{h:.10f}",
                  f"{threshold - tau*m:.10f}", prediction, threshold-prediction,
                  sep="\t")


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 60
        main()

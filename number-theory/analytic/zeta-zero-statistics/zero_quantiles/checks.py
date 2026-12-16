#!/usr/bin/env python3
"""Enclose all arithmetic constants in the median transition using rational arithmetic.

Every interval operation rounds OUTWARD to a common decimal grid, so even
intermediate results have rational endpoints. No scipy, mpmath, or data needed.
"""

from dataclasses import dataclass
from fractions import Fraction as F

GRID = 10**30
TERMS = 120


def floor(x):
    return x.numerator // x.denominator


def ceil(x):
    return -floor(-x)


@dataclass(frozen=True)
class Interval:
    lo: F
    hi: F

    def __add__(self, other):
        other = interval(other)
        return enclose(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-interval(other))

    def __rsub__(self, other):
        return interval(other) - self

    def __mul__(self, other):
        other = interval(other)
        products = [x * y for x in (self.lo, self.hi) for y in (other.lo, other.hi)]
        return enclose(min(products), max(products))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = interval(other)
        if other.lo <= 0 <= other.hi:
            raise ZeroDivisionError("Interval contains zero")
        return self * enclose(1 / other.hi, 1 / other.lo)

    def __rtruediv__(self, other):
        return interval(other) / self


def enclose(lo, hi):
    assert lo <= hi
    return Interval(F(floor(lo * GRID), GRID), F(ceil(hi * GRID), GRID))


def interval(x):
    return x if isinstance(x, Interval) else Interval(F(x), F(x))


def arctan(x):
    """Alternating Taylor series, with the first discarded term as error."""
    x = interval(x)
    assert 0 <= x.lo <= x.hi < 1
    total, power, square = interval(0), x, x * x
    for j in range(TERMS):
        term = power / (2*j + 1)
        total += term if j % 2 == 0 else -term
        power *= square
    bound = (power / (2*TERMS + 1)).hi
    return total + Interval(-bound, bound)


def atanh(x):
    """Positive Taylor series, with a geometric bound on the rest."""
    x = interval(x)
    assert 0 <= x.lo <= x.hi < 1
    total, power, square = interval(0), x, x * x
    for j in range(TERMS):
        total += power / (2*j + 1)
        power *= square
    bound = (power / ((2*TERMS + 1) * (1-square))).hi
    return total + Interval(F(0), bound)


def minus_lower_log_moment(a):
    """Integral of -log(s)/(s^2+a) on [0,1] via a positive geometric series.

    Let I_k = integral (1-s^2)^k ds. The integral with the extra factor
    -log(s) is I_k sum_{j=0}^k 1/(2j+1), by differentiating the elementary
    beta integral. The remaining series is bounded using -int log(s) ds = 1.
    """
    ratio = 1 / (1 + a)
    beta, odd_sum, power = interval(1), interval(1), ratio
    total = interval(0)
    for k in range(TERMS):
        total += beta * odd_sum * power
        beta *= F(2*(k+1), 2*k + 3)
        odd_sum += F(1, 2*k + 3)
        power *= ratio
    # The first discarded power is ratio**(TERMS+1).
    bound = (power / (1-ratio)).hi
    return total + Interval(F(0), bound)


def upper_log_moment(a):
    """Integral of log(s)/(s^2-a) on [1,infinity), using s -> 1/s."""
    total, power = interval(0), interval(1)
    for k in range(TERMS):
        total += power / (2*k + 1)**2
        power *= a
    bound = (power / ((1-a) * (2*TERMS + 1)**2)).hi
    return total + Interval(F(0), bound)


def print_interval(name, value, places=9):
    scale = 10**places

    def decimal_from_integer(n):
        sign = "-" if n < 0 else ""
        whole, frac = divmod(abs(n), scale)
        return f"{sign}{whole}.{frac:0{places}d}"

    low = decimal_from_integer(floor(scale * value.lo))
    high = decimal_from_integer(ceil(scale * value.hi))
    print(f"{name:24s} [{low}, {high}]")


def main():
    pi = 16*arctan(F(1, 5)) - 4*arctan(F(1, 239))  # Machin's identity

    def root_function(x):
        return pi/4 + arctan((1-x)/(1+x)) - atanh(x)

    w_left = interval("0.73409551375890")
    w_right = interval("0.73409551375893")
    assert root_function(w_left).lo > 0 > root_function(w_right).hi
    w = Interval(w_left.lo, w_right.hi)  # root function strictly decreases
    a = w*w
    g = atanh(w)/w
    cstar = 4*g/pi
    log_c = 2*atanh((cstar-1)/(cstar+1))
    p = (g + 1/(1+a))/(2*a)
    q = (1/(1-a) - g)/(2*a)
    low = -minus_lower_log_moment(a)
    high = upper_log_moment(a)
    b = (q*low + p*high)/(p+q)
    delta = 2*(b + g*log_c)
    variance = 4*p*q/(p+q)
    shift = 2*delta/pi
    assert b.lo > 0 and delta.lo > 0 and variance.lo > 0
    for name, val in [
        ("w", w), ("A = w^2", a), ("g", g), ("c_star", cstar),
        ("P", p), ("Q", q), ("l", low), ("h", high), ("B", b),
        ("Delta", delta), ("v", variance), ("Delta/v", delta/variance),
        ("2 Delta/pi", shift),
    ]:
        print_interval(name, val)
    # Optional typical-median boundary c=1. Catalan's G = -l at A=1.
    catalan = minus_lower_log_moment(interval(1))
    p0, q0 = pi/8 + F(1, 4), pi/8 - F(1, 4)
    rate = catalan*catalan*(1/p0 + 1/q0)/(4*pi)
    print_interval("Catalan's G", catalan)
    print_interval("G^2(1/P0+1/Q0)/(4pi)", rate)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Certify the sign of the uncorrected arithmetic crossover at two quantiles.

Write s = tau*kappa, so kappa is the limiting free tilt of the signed
quantile deficit and the lower and upper rate shifts are A=s/k and -s,
where k=tau/(1-tau). With M=L+U, c_*=2M/pi and the regression-corrected
logarithmic moment J defined below, Delta=J+M log(c_*) is the coefficient
of the free tilted mean minus the nominal cap (positive for the median).

Only Python's standard library is needed. Every displayed endpoint is rounded
outwards from a rational enclosure. N=160 positive or alternating terms suffice.
"""

from fractions import Fraction as F

SCALE = 10**35
N = 160


class Box:
    """Closed interval with rational endpoints on an outward-rounded grid."""

    def __init__(self, lo, hi=None):
        lo = F(lo)
        hi = lo if hi is None else F(hi)
        assert lo <= hi
        self.lo = F((lo * SCALE).__floor__(), SCALE)
        self.hi = F((hi * SCALE).__ceil__(), SCALE)

    def __add__(self, other):
        other = box(other)
        return Box(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-box(other))

    def __rsub__(self, other):
        return box(other) - self

    def __mul__(self, other):
        other = box(other)
        products = [a * b for a in (self.lo, self.hi)
                      for b in (other.lo, other.hi)]
        return Box(min(products), max(products))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = box(other)
        assert other.lo * other.hi > 0
        return self * Box(1 / other.hi, 1 / other.lo)

    def __rtruediv__(self, other):
        return box(other) / self


def box(x):
    return x if isinstance(x, Box) else Box(x)


def symmetric(error):
    return Box(-error, error)


def atan_small(x):
    """Alternating arctangent series with first omitted term bound."""
    x = box(x)
    assert 0 < x.lo <= x.hi < 1
    power, total = x, box(0)
    for j in range(N):
        total += power / (2*j+1)
        power *= -x*x
    err = max(abs(power.lo), abs(power.hi)) / (2*N+1)
    return total + symmetric(err)


PI = 16*atan_small(F(1, 5)) - 4*atan_small(F(1, 239))  # Machin's identity


def logarithm(x):
    """Use log(x)=2 atanh((x-1)/(x+1)) with a geometric tail bound."""
    y = (x-1)/(x+1)
    rho = max(abs(y.lo), abs(y.hi))
    assert rho < 1
    power, total = y, box(0)
    for j in range(N):
        total += power / (2*j+1)
        power *= y*y
    err = max(abs(power.lo), abs(power.hi)) / ((2*N+1)*(1-rho*rho))
    return 2*(total + symmetric(err))


def band_integrals(s, k):
    """Return L, U and their logarithmic moments J_L, J_U; A=s/k."""
    A = s/k
    q = 1/(1+A)
    # Expand (r^2+A)^(-1) as sum q^(j+1)(1-r^2)^j on [0,1].
    # beta_j=integral (1-r^2)^j dr, and beta_j*h_j inserts -log r.
    qpow, beta, h = q, box(1), box(1)
    low, lowlog = box(0), box(0)
    # On the upper band set t=1/r and expand (1-s t^2)^(-1).
    spow, upper, upperlog = box(1), box(0), box(0)
    for j in range(N):
        low += qpow*beta
        lowlog += qpow*beta*h
        upper += spow/(2*j+1)
        upperlog += spow/(2*j+1)**2
        qpow *= q
        spow *= s
        beta *= F(2*j+2, 2*j+3)
        h += F(1, 2*j+3)
    # The integrals of both 1 and -log r on [0,1] are one.
    low_tail = Box(0, (qpow/(1-q)).hi)
    high_tail = Box(0, (spow/(1-s)).hi)
    return (low + low_tail, upper + high_tail,
            -(lowlog + low_tail), upperlog + high_tail)


def display(x, digits=10):
    scale = 10**digits
    def fmt(z):
        sign = '-' if z < 0 else ''
        i, f = divmod(abs(z), scale)
        return f'{sign}{i}.{f:0{digits}d}'
    return f'[{fmt((x.lo*scale).__floor__())}, {fmt((x.hi*scale).__ceil__())}]'


def verify(tau, a, b, sign):
    k = tau/(1-tau)
    # s=w^2 is the unique zero of the strictly decreasing L(s/k)-k U(-s).
    # It suffices to check the signs at the two endpoints.
    for end, side in [(a, 1), (b, -1)]:
        L, U, _, _ = band_integrals(box(end), k)
        assert (side*(L-k*U)).lo > 0
    s = Box(a, b)
    A = s/k
    L, U, JL, JU = band_integrals(s, k)
    # Closed expressions for integrals of the squared reciprocal rates.
    VL = (L + 1/(1+A))/(2*A)
    VU = (1/(1-s) - U)/(2*s)
    C = (-(1-tau)*VL + tau*VU)/((1-tau)**2*VL + tau**2*VU)
    J = JL + JU - C*(-(1-tau)*JL + tau*JU)
    M = L + U
    cstar = 2*M/PI
    delta = J + M*logarithm(cstar)
    assert (sign*delta).lo > 0
    print(f'tau = {tau}\n  w^2 in {display(s, 12)}')
    print(f'  c_* in {display(cstar)}\n  Delta in {display(delta)}')



def verify_small_quantile_limit():
    """Prove the strict negative upper bound in equation (20) using fractions."""
    lower, upper = F("0.6948"), F("0.695")

    def partial(x):
        return sum(x**(j + 1) / (2*j + 1) for j in range(32))

    assert partial(lower) + lower**33 / (65*(1-lower)) < 1 < partial(upper)
    upper_h = (1 + upper/9 + upper**2/25 + upper**3/49
               + upper**4/(81*(1 - upper)))
    bound = (2/(F("3.14")*lower) - 1 - (2*lower - 1)
             + 2*lower*(1 - lower)*upper_h)
    assert bound < F("-0.0009")
    print("Limit of Delta/M as tau tends to zero is below -0.0009.")


if __name__ == '__main__':
    verify_small_quantile_limit()
    verify(F(1, 1000), F('0.6946129420495'), F('0.6946129420496'), -1)
    verify(F(1, 2), F('0.5388962233208'), F('0.5388962233212'), 1)

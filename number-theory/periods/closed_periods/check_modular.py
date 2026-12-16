#!/usr/bin/env python3
"""
Numerical sanity checks for the classical facts about the Ramanujan Delta
function that are quoted in the paper (Section 7).  Nothing here tests a
transcendence statement; the checks only confirm normalisations:

  (1) r_n := int_0^infty Delta(it) t^n dt = n! (2 pi)^(-n-1) L(Delta, n+1),
      0 <= n <= 10, and the symmetry r_n = r_{10-n};
  (2) Manin's coefficients theorem: r_n / r_0 is rational for even n and
      r_n / r_1 is rational for odd n (small rational numbers are recovered
      from 50-digit floating point values and then re-checked);
  (3) the Petersson norm <Delta,Delta> (integral over the standard
      fundamental domain of |Delta|^2 y^12 dx dy / y^2) is a rational multiple
      of r_0 * r_1  (so <Delta,Delta> is, up to a rational factor, the product
      of an even and an odd period);
  (4) L(Delta, m) is nonzero for 1 <= m <= 11.

Requires mpmath.  Run:  python3 check_modular.py
"""
from fractions import Fraction
import mpmath as mp

mp.mp.dps = 60


def tau_list(nmax):
    """Ramanujan tau(1..nmax) from q * prod (1-q^n)^24, exact integers."""
    # coefficients of prod_{n>=1} (1-q^n)^24 up to q^(nmax-1)
    coeffs = [0] * nmax
    coeffs[0] = 1
    for n in range(1, nmax):
        for _ in range(24):
            for j in range(nmax - 1, n - 1, -1):
                coeffs[j] -= coeffs[j - n]
    return [None] + coeffs  # tau(m) = coeffs[m-1]


NMAX = 60
TAU = tau_list(NMAX)
assert TAU[1:11] == [1, -24, 252, -1472, 4830, -6048, -16744, 84480, -113643, -115920]


def Lambda(s):
    """Completed L-function  Lambda(s) = (2 pi)^(-s) Gamma(s) L(Delta, s)
       = int_0^infty Delta(it) t^(s-1) dt, via the functional equation
       Delta(i/t) = t^12 Delta(it)."""
    tot = mp.mpf(0)
    for m in range(1, NMAX):
        a = 2 * mp.pi * m
        tot += TAU[m] * (mp.gammainc(s, a) / a ** s + mp.gammainc(12 - s, a) / a ** (12 - s))
    return tot


def as_small_rational(x, maxden=10 ** 9):
    """Recover a rational number of small height from a float, or None."""
    fr = Fraction(str(mp.nstr(x, 45))).limit_denominator(maxden)
    if abs(mp.mpf(fr.numerator) / fr.denominator - x) < mp.mpf(10) ** (-40) * max(1, abs(x)):
        return fr
    return None


def delta(tau):
    q = mp.exp(2j * mp.pi * tau)
    tot = mp.mpc(0)
    qm = mp.mpc(1)
    for m in range(1, 30):
        qm *= q
        tot += TAU[m] * qm
    return tot


def petersson():
    mp.mp.dps = 30
    def inner(x):
        y0 = mp.sqrt(1 - x * x)
        return mp.quad(lambda y: abs(delta(mp.mpc(x, y))) ** 2 * y ** 10, [y0, y0 + 1, y0 + 3, y0 + 8, mp.inf])
    # integrand is even in x
    val = 2 * mp.quad(inner, [0, mp.mpf(1) / 4, mp.mpf(1) / 2])
    mp.mp.dps = 60
    return val


def main():
    r = [Lambda(n + 1) for n in range(11)]
    print("periods r_n = int_0^oo Delta(it) t^n dt")
    for n in range(11):
        print("  r_%-2d = %s" % (n, mp.nstr(r[n], 30)))
    # (1) symmetry
    for n in range(11):
        assert abs(r[n] - r[10 - n]) < mp.mpf(10) ** (-50)
    # relation to L-values and non-vanishing (4)
    for m in range(1, 12):
        L = (2 * mp.pi) ** m / mp.factorial(m - 1) * r[m - 1]
        assert abs(L) > mp.mpf(10) ** (-3)
    print("symmetry r_n = r_{10-n} and L(Delta,m) != 0 (1<=m<=11): ok")
    # (2) rational ratios
    print("rational ratios (Manin's coefficients theorem)")
    for n in range(0, 11, 2):
        fr = as_small_rational(r[n] / r[0])
        assert fr is not None, n
        print("  r_%-2d / r_0 = %s" % (n, fr))
    for n in range(1, 11, 2):
        fr = as_small_rational(r[n] / r[1])
        assert fr is not None, n
        print("  r_%-2d / r_1 = %s" % (n, fr))
    # even and odd periods are not rationally proportional with small height
    assert as_small_rational(r[1] / r[0], 10 ** 6) is None
    # (3) Petersson norm
    pet = petersson()
    print("<Delta,Delta> = %s" % mp.nstr(pet, 22))
    ratio = pet / (r[0] * r[1])
    fr = Fraction(str(mp.nstr(ratio, 18))).limit_denominator(10 ** 6)
    err = abs(mp.mpf(fr.numerator) / fr.denominator - ratio)
    print("<Delta,Delta> / (r_0 r_1) = %s  ~ %s  (difference %s)" % (mp.nstr(ratio, 18), fr, mp.nstr(err, 3)))
    assert err < mp.mpf(10) ** (-14)
    print("All checks passed. No transcendence assertion was tested.")


if __name__ == "__main__":
    main()

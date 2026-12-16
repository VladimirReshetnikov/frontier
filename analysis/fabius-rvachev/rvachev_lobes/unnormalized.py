#!/usr/bin/env python3
"""unnormalized.py -- the peak moments without the gauge (Theorem 4.8), numerical check.

For the shell [2^(n-1), 2^n) the script evaluates

        sum_m M_m^q  /  int_{2^(n-1)}^{2^n} |Phi(x)|^q dx ,       M_m = max_{[m,m+1]} |Phi| ,

directly from Phi(x) = prod_{h>=0} sinc(pi x / 2^h), with no normalisation by the gauge
(the common factor of the shell is removed only to avoid underflow).  By Theorem 4.8 the
ratio tends to R_q:  R_1 = 1.9237475251...,  R_2 = 2.4885108946...

Double precision; evidence, not proof.     Run:  python unnormalized.py [nmax]   (default 17)
"""
import sys

import numpy as np


def log_abs_phi(x):
    s = np.zeros_like(x)
    for h in range(70):
        u = np.pi * x / 2.0 ** h
        s += np.log(np.abs(np.sin(u) / u))
    return s


def main():
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 17
    gx, gw = np.polynomial.legendre.leggauss(40)
    gx = (gx + 1) / 2
    gw = gw / 2
    r = (np.sqrt(5) - 1) / 2
    print("   n      q = 1           q = 2")
    for n in range(4, nmax + 1):
        m = np.arange(2 ** (n - 1), 2 ** n, dtype=float)
        lo = np.zeros_like(m)
        hi = np.ones_like(m)
        for _ in range(60):                      # golden section on the concave log|Phi|
            a = hi - r * (hi - lo)
            b = lo + r * (hi - lo)
            left = log_abs_phi(m + a) < log_abs_phi(m + b)
            lo = np.where(left, a, lo)
            hi = np.where(left, hi, b)
        peak = log_abs_phi(m + (lo + hi) / 2)
        ref = peak.max()
        vals = [log_abs_phi(m + xg) - ref for xg in gx]
        out = []
        for q in (1.0, 2.0):
            num = np.sum(np.exp(q * (peak - ref)))
            den = sum(wg * np.sum(np.exp(q * v)) for wg, v in zip(gw, vals))
            out.append(num / den)
        print("  %2d   %.10f   %.10f" % (n, out[0], out[1]))
    print("limit  1.9237475251   2.4885108946     (R_1 and R_2)")


if __name__ == "__main__":
    main()

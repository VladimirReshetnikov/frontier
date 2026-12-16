#!/usr/bin/env python3
"""peaks.py -- the finite-level formulas for the peak constants (numerical).

Quantities (notation of the paper)
    phi_K(r,t) = prod_{h=0}^{K} |sin(pi (r+t)/2^h)|,   0 <= r < 2^K,  0 <= t <= 1
    Psi_K(r)   = max_t phi_K(r,t)
    tau_{K,r}  = argmax_t phi_K(r,t)
    R_{q,K}    = rho_q^{-(K+1)} 2^{-K} sum_r Psi_K(r)^q h_q((r+tau_{K,r})/2^K) / int_0^1 h_q
                                                                                 (Theorem 4.1)
    gamma_{0,K}= 2^{-K} sum_r max_t sum_{h=0}^{K} log|2 sin(pi (r+t)/2^h)|        (Theorem 5.4)
    p_q(t)     = sin(pi t)^q h_q(t) / (rho_q int h_q)                             (Corollary 3.2)
    log A_0    = 2 int_{1/2}^1 log N_0(y) dy,  N_0 = |Phi| / E_{kappa_0}              (Theorem 5.4)

rho_q and h_q are obtained by Chebyshev collocation of the transfer operator L_q in double
precision.  Everything printed here is numerical evidence; the rigorous enclosures of the
paper are produced by certify.py.

Run:  python peaks.py [Kmax]      (default Kmax = 20; about two minutes)
"""
import sys

import numpy as np
from numpy.polynomial import chebyshev as Cb


def collocation(q, n=64):
    """Perron root and Chebyshev coefficients (on [0,1]) of the eigenfunction of L_q."""
    j = np.arange(n + 1)
    x = (1 - np.cos(np.pi * j / n)) / 2
    w = np.ones(n + 1)
    w[0] = w[n] = 0.5
    w *= (-1.0) ** j

    def interp(pts):
        d = pts[:, None] - x[None, :]
        exact = np.abs(d) < 1e-15
        d = np.where(exact, 1.0, d)
        c = w[None, :] / d
        m = c / c.sum(axis=1)[:, None]
        m[np.any(exact, axis=1)] = 0.0
        ii = np.where(exact)
        m[ii[0], ii[1]] = 1.0
        return m

    lq = 0.5 * (np.sin(np.pi * x / 2)[:, None] ** q * interp(x / 2)
                + np.cos(np.pi * x / 2)[:, None] ** q * interp((x + 1) / 2))
    ev, vec = np.linalg.eig(lq)
    i = np.argmax(ev.real)
    h = vec[:, i].real
    h = h / h[np.argmax(np.abs(h))]
    return ev[i].real, Cb.chebfit(2 * x - 1, h, n)


def lobe_max(K, block=1 << 14):
    """argmax t and log Psi_K(r) for all r < 2^K (Newton on the concave log-product)."""
    R = 1 << K
    sc = 0.5 ** np.arange(K + 1)
    tt = np.empty(R)
    lm = np.empty(R)
    for start in range(0, R, block):
        r = np.arange(start, min(start + block, R), dtype=float)
        t = np.full(r.size, 0.5)
        lo = np.zeros(r.size)
        hi = np.ones(r.size)
        for _ in range(80):
            u = np.pi * (r[:, None] + t[:, None]) * sc[None, :]
            sn = np.sin(u)
            d1 = (np.pi * sc[None, :] * np.cos(u) / sn).sum(axis=1)
            d2 = -((np.pi * sc[None, :] / sn) ** 2).sum(axis=1)
            lo = np.where(d1 > 0, t, lo)
            hi = np.where(d1 > 0, hi, t)
            tn = t - d1 / d2
            tn = np.where((tn > lo) & (tn < hi), tn, 0.5 * (lo + hi))
            done = np.max(np.abs(tn - t)) < 2e-16
            t = tn
            if done:
                break
        u = np.pi * (r[:, None] + t[:, None]) * sc[None, :]
        tt[start:start + r.size] = t
        lm[start:start + r.size] = np.log(np.abs(np.sin(u))).sum(axis=1)
    return tt, lm


def log_A0():
    """log A_0 = 2 int_{1/2}^1 log N_0(y) dy; the integrand has a logarithmic singularity at y = 1."""
    from mpmath import mp, mpf, sin, pi, log, quad
    mp.dps = 25
    a = log(2)
    k0 = mpf(3) / 2 + log(pi) / a

    def log_n0(y):
        s = mpf(0)
        h = 0
        while True:
            u = pi * y / mpf(2) ** h
            s += log(abs(sin(u) / u))
            if u < mpf(10) ** (-14):
                break
            h += 1
        return s + k0 * log(y) + log(y) ** 2 / (2 * a)

    pts = [mpf(1) / 2, mpf(3) / 4, mpf(7) / 8, mpf(15) / 16, mpf(31) / 32, mpf(63) / 64, mpf(1)]
    return float(2 * quad(log_n0, pts))


def main():
    kmax = int(sys.argv[1]) if len(sys.argv) > 1 else 20
    ks = list(range(4, kmax + 1, 2))
    data = {K: lobe_max(K) for K in ks}

    print("transfer operator data (Chebyshev collocation, degree 64)")
    print("   q    rho_q               p_q(1/2)        p_q(1/4)")
    spec = {}
    for q in (1.0, 2.0, 3.0, 4.0):
        rho, coef = collocation(q)
        integ = Cb.chebint(coef)
        Hf = lambda v, integ=integ: Cb.chebval(2 * np.asarray(v) - 1, integ) / 2
        hval = lambda v, coef=coef: Cb.chebval(2 * np.asarray(v) - 1, coef)
        tot = float(Hf(1.0) - Hf(0.0))
        spec[q] = (rho, Hf, hval, tot)
        p = lambda t: np.sin(np.pi * t) ** q * hval(t) / (rho * tot)
        print("  %3g   %.15f   %.12f  %.12f" % (q, rho, p(0.5), p(0.25)))

    print("\npeak constants R_{q,K} = rho^{-(K+1)} 2^{-K} sum_r Psi_K(r)^q h_q(v_r) / int h_q,  v_r = (r+tau_r)/2^K")
    print("   K      q=1             q=2             q=3             q=4")
    for K in ks:
        t, lm = data[K]
        R = 1 << K
        vstar = (np.arange(R) + t) / R
        row = []
        for q in (1.0, 2.0, 3.0, 4.0):
            rho, Hf, hval, tot = spec[q]
            row.append(np.sum(np.exp(q * lm - (K + 1) * np.log(rho)) * hval(vstar)) / R / tot)
        print("  %2d   %.11f   %.11f   %.11f   %.11f" % (K, *row))

    print("\ngeometric-mean peak constant gamma_{0,K} and its second Richardson extrapolant")
    print("(the error behaves like (alpha K + beta) 2^{-K}; second column: 4 g_K - 4 g_{K-1} + g_{K-2})")
    gam = {}
    for K in range(8, kmax + 1):
        if K in data:
            lm = data[K][1]
        else:
            lm = lobe_max(K)[1]
        gam[K] = float(np.mean(lm) + (K + 1) * np.log(2.0))
    for K in range(8, kmax + 1):
        ext = 4 * gam[K] - 4 * gam[K - 1] + gam[K - 2] if K - 2 in gam else float("nan")
        print("  %2d   %.10f   %.9f" % (K, gam[K], ext))
    gamma0 = 4 * gam[kmax] - 4 * gam[kmax - 1] + gam[kmax - 2]
    logA0 = log_A0()
    print("\nlog A_0 = 2 int_{1/2}^1 log N_0 = %.9f   (tanh-sinh quadrature, mpmath)" % logA0)
    print("log A_0 + gamma_0 = %.8f   (limit of the shell mean of log(M_m / E_{kappa_0}(m)))" % (logA0 + gamma0))
    print("exp(gamma_0) = %.5f" % np.exp(gamma0))

    print("\nmean lobe profiles p_q(t) (for the figure)")
    ts = np.linspace(0, 1, 21)
    print("    t      p_1(t)      p_2(t)      p_4(t)   (pi/2) sin(pi t)")
    rho1, _, h1, tot1 = spec[1.0]
    rho2, _, h2, tot2 = spec[2.0]
    rho4, _, h4, tot4 = spec[4.0]
    for t in ts:
        print("  %.2f   %.6f   %.6f   %.6f   %.6f" % (
            t, np.sin(np.pi * t) * h1(t) / (rho1 * tot1), np.sin(np.pi * t) ** 2 * h2(t) / (rho2 * tot2),
            np.sin(np.pi * t) ** 4 * h4(t) / (rho4 * tot4), np.pi / 2 * np.sin(np.pi * t)))


if __name__ == "__main__":
    main()

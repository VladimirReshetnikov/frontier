#!/usr/bin/env python3
"""envelope.py -- numerical companions to Section 7 (high precision, not interval arithmetic).

Prints
  * the terminal profile G(eps) on a grid (data of the figure in Section 7),
  * the monotone bounds  mu_k = max_y U_k(y)  ->  N(2/3)  and  v_l = max_w V_l(w)  ->  C_*,
  * the values N(M/3) on the first rays (the ray of 2/3 wins),
  * the first-order coefficient beta of Proposition 7.10,
  * the suprema of N over the champion lobes and the points 2^n (2/3) + sigma_n eps*.

Notation as in the paper:  N(x) = |Phi(x)| x^kappa exp((log x)^2/(2 log 2)),  kappa = kappa_infinity,
g = |sin(pi .)|/lambda,  U_k(y) = N(y) g(2y)...g(2^k y) g(2^{k+1} y)^{1/3},  V_l(w) = g(w)^{2/3} g(2w)...g(2^l w).

Run:  python envelope.py        (mpmath and numpy; about a minute)
"""
import numpy as np
from mpmath import mp, mpf, sin, pi, log, exp, sqrt, findroot, diff, nstr

mp.dps = 30
A2 = log(2)
LAM = sqrt(3) / 2
KINF = mpf(3) / 2 + log(pi / sqrt(3)) / A2


def Phi(x):
    x = mpf(x)
    p = mpf(1)
    h = 0
    while True:
        u = pi * x / mpf(2) ** h
        p *= sin(u) / u
        if abs(u) < mpf(10) ** (-mp.dps // 2 - 2):
            return p
        h += 1


def N(x):
    x = mpf(x)
    return abs(Phi(x)) * x ** KINF * exp(log(x) ** 2 / (2 * A2))


def g(z):
    return abs(sin(pi * z)) / LAM


def G(eps, H=120):
    p = mpf(1)
    for h in range(H):
        p *= sin(pi / 3 + pi * eps * (mpf(-1) / 2) ** h) / LAM
    return p


def U(y, k):
    v = N(y)
    for j in range(1, k + 1):
        v *= g(2 ** j * y)
    return v * g(2 ** (k + 1) * y) ** (mpf(1) / 3)


def V(w, l):
    v = g(w) ** (mpf(2) / 3)
    for i in range(1, l + 1):
        v *= g(2 ** i * w)
    return v


# ---- double precision versions, used only to locate global maxima on a fine grid
def N_np(x):
    p = np.ones_like(x)
    for h in range(60):
        u = np.pi * x / 2.0 ** h
        p = p * np.sin(u) / u
    return np.abs(p) * x ** float(KINF) * np.exp(np.log(x) ** 2 / (2 * float(A2)))


def g_np(z):
    return np.abs(np.sin(np.pi * z)) / float(LAM)


def U_np(y, k):
    v = N_np(y)
    for j in range(1, k + 1):
        v = v * g_np(2.0 ** j * y)
    return v * g_np(2.0 ** (k + 1) * y) ** (1.0 / 3)


def V_np(w, l):
    v = g_np(w) ** (2.0 / 3)
    for i in range(1, l + 1):
        v = v * g_np(2.0 ** i * w)
    return v


def global_max(f_np, f_mp, lo, hi, n=1 << 18):
    """Global maximum on [lo, hi]: grid scan in double precision, then golden section
    in mpmath on the two grid cells around the best grid point."""
    xs = np.linspace(lo, hi, n + 1)
    i = int(np.argmax(f_np(xs)))
    a = mpf(float(xs[max(i - 1, 0)]))
    b = mpf(float(xs[min(i + 1, n)]))
    return golden(f_mp, a, b)


def golden(f, lo, hi, it=140):
    r = (sqrt(5) - 1) / 2
    for _ in range(it):
        m1 = hi - r * (hi - lo)
        m2 = lo + r * (hi - lo)
        if f(m1) < f(m2):
            lo = m1
        else:
            hi = m2
    x = (lo + hi) / 2
    return x, f(x)


def main():
    eps = findroot(lambda e: diff(lambda t: log(G(t)), e), mpf("0.0737"))
    Cstar = G(eps)
    Cray = N(mpf(2) / 3)
    print("eps*  =", nstr(eps, 25))
    print("C_*   =", nstr(Cstar, 25))
    print("N(2/3)=", nstr(Cray, 25))
    print("c_inf =", nstr(Cray * Cstar, 25))

    print("\nterminal profile G(eps)")
    for i in range(-12, 21):
        e = mpf(i) / 40
        print("  %+.3f  %s" % (float(e), nstr(G(e), 10)))

    print("\nmonotone bounds:  mu_k = max_{[1/2,1]} U_k  and  v_l = max_w V_l  (global maxima)")
    print("   k   argmax U_k - 2/3   mu_k / N(2/3) - 1      l   v_l / C_* - 1    eps at the maximiser")
    for k in range(0, 11):
        yk, uk = global_max(lambda y: U_np(y, k), lambda y: U(y, k), 0.5, 1.0)
        wl, vl = global_max(lambda w: V_np(w, k), lambda w: V(w, k), 0.0, 0.5)
        epsl = (wl - mpf(1) / 3) * (-2) ** k
        print("  %2d   %s   %s        %2d   %s   %s"
              % (k, nstr(yk - mpf(2) / 3, 5), nstr(uk / Cray - 1, 6), k, nstr(vl / Cstar - 1, 6), nstr(epsl, 8)))

    # first-order term of the shell suprema (Proposition 7.10)
    ell = diff(lambda y: log(N(y)), mpf(2) / 3) + 2 * pi / (3 * sqrt(3))
    beta = -eps * ell
    print("\nfirst-order term:  log sup_{shell n} N = log c_inf + beta (-1/2)^n + O(4^-n)")
    print("  ell  = (log U_0)'(2/3) = (log N)'(2/3) + 2 pi/(3 sqrt 3) =", nstr(ell, 20))
    print("  beta = -eps* ell =", nstr(beta, 20))

    print("\nrays: N(M/3), M odd, 3 does not divide M  (N is constant on {2^j M/3})")
    vals = sorted(((N(mpf(M) / 3), M) for M in range(1, 200, 2) if M % 3), reverse=True)
    for v, M in vals[:8]:
        print("  M = %3d   N(M/3) = %s" % (M, nstr(v, 16)))

    print("\nchampion points x = 2^n (2/3) + sigma_n eps*, sigma_n = +1 (n odd), -1 (n even)")
    print("   n   lobe J_n       N(x)                 sup over the lobe          argmax - 2^n(2/3)   (-2)^n log(sup/c_inf)")
    cinf = Cray * Cstar
    for n in range(1, 25):
        base = mpf(2) ** n * 2 / 3
        sig = 1 if n % 2 else -1
        J = int(base)
        xs = findroot(lambda x: diff(lambda t: log(N(t)), x), base + sig * eps)
        print("  %2d   %-9d  %s   %s   %s   %s" % (n, J, nstr(N(base + sig * eps), 15), nstr(N(xs), 15),
                                              nstr(xs - base, 10), nstr((-2) ** n * log(N(xs) / cinf), 10)))


if __name__ == "__main__":
    main()

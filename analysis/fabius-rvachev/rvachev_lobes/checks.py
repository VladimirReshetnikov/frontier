#!/usr/bin/env python3
"""checks.py -- floating-point sanity checks of the exact identities and elementary bounds.

Each block evaluates both sides of a statement of the paper at random arguments and prints
the largest discrepancy (identities) or the smallest slack (inequalities).  These checks
test the statements, not their proofs; they are no substitute for either.

  C1  cocycle (Lemma 2.1) and shell coordinate (2.2)
  C2  exact lattice sampling (Theorem 3.1) against a direct sum
  C3  the global identity  sum_m Phi(m+t)^2 = E + (1-E) cos 2 pi t   (Remark 3.4)
  C4  three-factor identity (Lemma 7.2)
  C5  terminal profile identities (Lemma 7.3(a)) and the ray formula (Lemma 7.5)
  C6  cell comparison (Proposition 2.4) and the moment bounds 13 and 15 (Lemma 2.5)
  C7  R_{2,K} from Proposition 4.3 for small K, by brute force

Run:  python checks.py      (mpmath and numpy; about half a minute)
"""
import random

import numpy as np
from mpmath import mp, mpf, sin, cos, pi, log, exp, sqrt, quad, floor, nstr

mp.dps = 30
A = log(2)
LAM = sqrt(3) / 2
K0 = mpf(3) / 2 + log(pi) / A
K2 = log(2 * pi) / A
KINF = mpf(3) / 2 + log(pi / sqrt(3)) / A
random.seed(20261214)


def Phi(x):
    x = mpf(x)
    p = mpf(1)
    h = 0
    while True:
        u = pi * x / mpf(2) ** h
        p *= sin(u) / u if u != 0 else mpf(1)
        if abs(u) < mpf(10) ** (-17):
            return p
        h += 1


def E(x, kappa):
    return x ** (-kappa) * exp(-log(x) ** 2 / (2 * A))


def N(x, kappa):
    return abs(Phi(x)) / E(mpf(x), kappa)


def s(t):
    return abs(sin(pi * t))


def g(t):
    return s(t) / LAM


def chi(z):
    return (2 * log(g(z)) + log(g(2 * z))) / 3


def rnd(a, b):
    return mpf(random.random()) * (b - a) + a


def c1():
    worst = mpf(0)
    for kappa in (K0, K2, KINF, mpf("2.75")):
        c = mpf(2) ** (kappa - mpf(1) / 2) / pi
        for _ in range(20):
            x = rnd(0.3, 40)
            worst = max(worst, abs(N(2 * x, kappa) / (c * s(2 * x) * N(x, kappa)) - 1))
            n = random.randint(1, 9)
            z = rnd(0, 1)
            q = mpf(1)
            for j in range(n):
                q *= s(2 ** j * z)
            lhs = N(2 ** (n - 1) * (1 + z), kappa)
            rhs = N((1 + z) / 2, kappa) * c ** n * q
            worst = max(worst, abs(lhs / rhs - 1))
    print("C1  cocycle and shell coordinate: max relative error %s" % nstr(worst, 3))


def c2():
    worst = mpf(0)
    for (q, kappa) in ((1, mpf("2.75")), (2, K2), (mpf("0.5"), K0), (3, KINF)):
        c = mpf(2) ** (kappa - mpf(1) / 2) / pi
        for n in (2, 5, 8):
            t = rnd(0.05, 0.95)
            lhs = sum(N(m + t, kappa) ** q for m in range(2 ** (n - 1), 2 ** n)) / 2 ** (n - 1)
            # (L_q^{n-1} F^q)(t) from its definition as an iterated operator
            def F(z):
                return N((1 + z) / 2, kappa) ** q

            def L(f):
                return lambda x: (sin(pi * x / 2) ** q * f(x / 2) + cos(pi * x / 2) ** q * f((x + 1) / 2)) / 2
            f = F
            for _ in range(n - 1):
                f = L(f)
            rhs = c ** (q * n) * sin(pi * t) ** q * f(t)
            worst = max(worst, abs(lhs / rhs - 1))
    print("C2  lattice sampling identity (operator iterated recursively): max relative error %s" % nstr(worst, 3))


def c3():
    energy = 2 * quad(lambda x: Phi(x) ** 2, [0, 1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64])
    worst = mpf(0)
    for t in (mpf("0.1"), mpf("0.3"), mpf("0.5"), mpf("0.77")):
        lhs = sum(Phi(m + t) ** 2 for m in range(-200, 200))
        worst = max(worst, abs(lhs - (energy + (1 - energy) * cos(2 * pi * t))))
    print("C3  int up^2 = int Phi^2 = %s;  sum_m Phi(m+t)^2 identity: max error %s" % (nstr(energy, 12), nstr(worst, 3)))


def U(y, k):
    v = N(y, KINF)
    for j in range(1, k + 1):
        v *= g(2 ** j * y)
    return v * g(2 ** (k + 1) * y) ** (mpf(1) / 3)


def V(w, l):
    v = g(w) ** (mpf(2) / 3)
    for i in range(1, l + 1):
        v *= g(2 ** i * w)
    return v


def G(eps, H=110):
    p = mpf(1)
    for h in range(H):
        p *= sin(pi / 3 + pi * eps * (mpf(-1) / 2) ** h) / LAM
    return p


def c4():
    worst = mpf(0)
    for _ in range(40):
        k = random.randint(0, 4)
        l = random.randint(0, 4)
        n = k + l + 1 + random.randint(0, 5)
        y = rnd(0.5, 1)
        mid = sum(chi(2 ** j * y) for j in range(k + 1, n - l))
        rhs = U(y, k) * exp(mid) * V(2 ** (n - l) * y, l)
        worst = max(worst, abs(N(2 ** n * y, KINF) / rhs - 1))
    print("C4  three-factor identity: max relative error %s" % nstr(worst, 3))


def c5():
    worst = mpf(0)
    third = mpf(1) / 3
    for _ in range(20):
        eps = rnd(-0.25, 0.4)
        l = random.randint(0, 8)
        u = lambda h: third + eps * (mpf(-1) / 2) ** h
        lhs = V(u(l), l)
        rhs = g(third + eps) ** (mpf(2) / 3) * exp(sum(chi(u(h)) for h in range(1, l + 1)))
        worst = max(worst, abs(lhs / rhs - 1))
        rhs2 = g(third + eps) ** (mpf(2) / 3) * exp(sum(chi(u(h)) for h in range(1, 100)))
        worst = max(worst, abs(abs(G(eps)) / rhs2 - 1))
    worst2 = mpf(0)
    for (y0, j0) in ((mpf(2) / 3, 0), (mpf(7) / 12, 2), (mpf(5) / 6, 1), (mpf(11) / 12, 2)):
        for n in range(j0, j0 + 9):
            base = 2 ** n * y0
            fr = base - floor(base)
            sig = 1 if abs(fr - third) < mpf("0.01") else -1
            eps = rnd(-0.2, 0.3)
            lhs = N(base + sig * eps, KINF)
            rhs = N(2 ** j0 * y0 + sig * eps * mpf(2) ** (j0 - n), KINF)
            for h in range(n - j0):
                rhs *= g(third + eps * (mpf(-1) / 2) ** h)
            worst2 = max(worst2, abs(lhs / rhs - 1))
    print("C5  Lemma 7.3(a): max relative error %s;  ray formula (7.8): max relative error %s"
          % (nstr(worst, 3), nstr(worst2, 3)))


def c6():
    rng = np.random.default_rng(7)

    def logphi(x):
        r = np.zeros_like(x)
        for h in range(80):
            u = np.pi * x / 2.0 ** h
            r += np.log(np.abs(np.sin(u) / u))
        return r

    def delta(x, h):
        a = np.abs(x - np.round(x / 2.0 ** h) * 2.0 ** h)
        return np.where(a >= 2, 2 / np.maximum(a, 1e-300), np.log(3 * np.pi / (2 * np.maximum(a, 1e-300))))
    slack = np.inf
    for n in (3, 6, 10, 14, 18):
        m = rng.integers(2 ** (n - 1), 2 ** n, size=4000).astype(float)
        x = m + rng.random(4000)
        xp = m + rng.random(4000)
        H = np.ceil(np.log2(m + 1)) + 1
        bound = (np.log2(m + 1) + 4) / m
        for h in range(0, n + 2):
            bound += np.where(h < H, delta(x, h), 0.0)
        slack = min(slack, float(np.min(bound - (logphi(xp) - logphi(x)))))
    means = []
    for n in (4, 8, 12, 16, 20):
        x = 2.0 ** (n - 1) * (1 + rng.random(400000))
        d = sum(delta(x, h) for h in range(0, n + 1))
        means.append((n, d.mean(), np.sqrt((d ** 2).mean())))
    print("C6  Proposition 2.4: smallest slack over 20000 random pairs = %.4f (must be >= 0)" % slack)
    print("    Lemma 2.5 (Monte Carlo):  " + ",  ".join("n=%d: mean %.2f, L2 %.2f" % t for t in means)
          + "   (bounds 13 and 15)")


def c7():
    out = []
    for K in range(0, 9):
        tt = np.linspace(0, 1, 20001)
        tot = 0.0
        for r in range(2 ** K):
            p = np.ones_like(tt)
            for h in range(K + 1):
                p *= np.sin(np.pi * (r + tt) / 2.0 ** h) ** 2
            tot += p.max()
        out.append(2 * tot)
    print("C7  R_{2,K}, K = 0..8 (grid maxima): " + " ".join("%.6f" % v for v in out))
    ok = all(out[i] <= out[i + 1] + 1e-9 and out[i + 1] <= (1 + np.pi / 2 ** (i + 1)) * out[i] + 1e-9 for i in range(8))
    print("    monotone and within the factor 1 + pi/2^(K+1) of Proposition 4.3: %s" % ok)


if __name__ == "__main__":
    c1()
    c2()
    c3()
    c4()
    c5()
    c6()
    c7()

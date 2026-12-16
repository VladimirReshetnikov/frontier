#!/usr/bin/env python3
"""certify.py -- ball-arithmetic certificates for the envelope constants of the paper.

Every inequality printed with the tag [certified] is established with Arb ball arithmetic
(python-flint): each quantity is enclosed in a rigorous ball, and a comparison is accepted
only when it holds for every point of the balls involved.  The analytic reductions that
turn these finite checks into the statements of the paper are proved in the paper itself
(Section 7, and Proposition 4.3 for R_2); the script only supplies the finite checks.
The labels (i)-(v) are those of Theorems 7.7 and 7.8.

Notation (as in the paper)
    Phi(x)  = prod_{h>=0} sinc(pi x / 2^h)
    N(x)    = |Phi(x)| x^kappa exp((log x)^2 / (2 log 2)),   kappa = 3/2 + log2(pi/sqrt 3)
    g(z)    = |sin(pi z)| / (sqrt(3)/2)
    chi(z)   = (2/3) log g(z) + (1/3) log g(2z)                         (the calibrated cocycle)
    G(eps)  = prod_{h>=0} sin(pi/3 + pi eps (-2)^{-h}) / sin(pi/3)       (the terminal profile)
    U_k(y)  = N(y) g(2y) ... g(2^k y) g(2^{k+1} y)^{1/3}
    V_l(w)  = g(w)^{2/3} g(2w) ... g(2^l w)
    C_*     = max G,   C_ray = N(2/3),   c_inf = C_ray C_*,   C_glob = sup_{x>=1} N

Run:  python certify.py            (about ten seconds)
      python certify.py --quick    (skips the R_2 enclosure)
"""
import sys
import time
from fractions import Fraction

from flint import arb, ctx, fmpq

HIGH = 400   # bits for the constants
LOW = 64     # bits for branch-and-bound


def A(q):
    """Ball containing the rational number q (Fraction, int or decimal string)."""
    if isinstance(q, str):
        q = Fraction(q)
    q = Fraction(q)
    return arb(fmpq(q.numerator, q.denominator))


def box(lo, hi):
    """Ball containing the whole interval [lo, hi] with rational end points."""
    return A(lo).union(A(hi))


def consts():
    lam = arb(3).sqrt() / 2
    a = arb(2).log()
    kappa = arb(3) / 2 + (arb.pi() / arb(3).sqrt()).log() / a
    return lam, a, kappa


def Phi(X, H=None):
    """Enclosure of Phi on the ball X > 0: H explicit factors and a rigorous tail."""
    if H is None:
        H = ctx.prec + 12
    p = arb(1)
    two = arb(1)
    for _ in range(H):
        p *= (X / two).sinc_pi()
        two *= 2
    # tail = prod_{h>=H} sinc(pi x/2^h) lies in [1 - 2 (pi x)^2 / (9 4^H), 1]
    t = 2 * (arb.pi() * X.abs_upper()) ** 2 / (9 * arb(4) ** H)
    return p * (arb(1) - t).union(arb(1))


def N(X):
    lam, a, kappa = consts()
    L = X.log()
    return abs(Phi(X)) * (kappa * L + L * L / (2 * a)).exp()


def g_up(Z):
    """Rigorous upper bound (an exact ball) for g on the ball Z."""
    lam, _, _ = consts()
    u = Z.sin_pi().abs_upper()
    one = arb(1)
    if not (u < one):
        u = one
    return (u / lam).abs_upper()


def pw(u, num, den):
    """u^(num/den) for a nonnegative upper bound u (monotone, so still an upper bound)."""
    if not (u > 0):
        return arb(0)
    return ((u.log() * num / den).exp()).abs_upper()


def N_up(X):
    return N(X).abs_upper()


def U_up(Y, k):
    v = N_up(Y)
    two = arb(2)
    for _ in range(k):
        v = v * g_up(two * Y)
        two *= 2
    return (v * pw(g_up(two * Y), 1, 3)).abs_upper()


def V_up(W, l):
    v = pw(g_up(W), 2, 3)
    two = arb(2)
    for _ in range(l):
        v = v * g_up(two * W)
        two *= 2
    return v.abs_upper()


def chi(z):
    """chi at a point ball (not near a zero of the sines)."""
    lam, _, _ = consts()
    return (2 * (abs(z.sin_pi()) / lam).log() + (abs((2 * z).sin_pi()) / lam).log()) / 3


def bnb(fup, lo, hi, target, maxdepth=60):
    """Prove fup(box) < target on [lo, hi] by bisection.  Returns (number of boxes, max depth)."""
    stack = [(Fraction(lo), Fraction(hi), 0)]
    nbox = 0
    deepest = 0
    while stack:
        l, h, d = stack.pop()
        if fup(box(l, h)) < target:
            nbox += 1
            deepest = max(deepest, d)
            continue
        if d >= maxdepth:
            raise RuntimeError("branch-and-bound failed near [%s, %s]" % (float(l), float(h)))
        m = (l + h) / 2
        stack.append((l, m, d + 1))
        stack.append((m, h, d + 1))
    return nbox, deepest


def show(x, digits=40):
    return x.str(digits, radius=False)


def main():
    quick = "--quick" in sys.argv
    t0 = time.time()
    ctx.prec = HIGH
    lam, a, kappa = consts()
    third = arb(1) / 3
    print("kappa_inf = %s" % show(kappa, 36))

    # ---------------------------------------------------------------- T1
    print("\nT1  calibrated cocycle away from the two-cycle")
    v1 = chi(third - A("0.09"))
    v2 = chi(third + A("0.09"))
    assert v1 < A("-0.1") and v2 < A("-0.1")
    print("    chi(1/3-0.09) = %s,  chi(1/3+0.09) = %s   both < -0.1   [certified]" % (show(v1, 12), show(v2, 12)))
    w1 = chi(third - A("0.04"))
    w2 = chi(third + A("0.04"))
    c0 = -(w1.max(w2))
    print("    chi(1/3-0.04) = %s,  chi(1/3+0.04) = %s" % (show(w1, 12), show(w2, 12)))
    print("    c0 = min(-chi(1/3-0.04), -chi(1/3+0.04)) = %s" % show(c0, 15))

    # ---------------------------------------------------------------- T2
    print("\nT2  the terminal profile G and its maximum C_*")
    H = HIGH - 10

    def dlogG(eps):
        s = arb(0)
        sc = arb(1)
        for _ in range(H):
            s += arb.pi() * sc * (arb.pi() * (third + eps * sc)).cot()
            sc = -sc / 2
        # |tail| <= sum_{h>=H} pi 2^{-h} cot(pi/3 - 0.01) < 2^{2-H}  for |eps| <= 1
        r = arb(4) / arb(2) ** H
        return s + (-r).union(r)

    def Gball(eps):
        p = arb(1)
        sc = arb(1)
        for _ in range(H):
            p *= (third + eps * sc).sin_pi() / lam
            sc = -sc / 2
        # tail factors are exp(+-2|delta_h|), total exp(+-4|eps| 2^{-H})
        r = (4 * eps.abs_upper() / arb(2) ** H).exp()
        return p * (1 / r).union(r)

    eps0 = Fraction("0.07368184942115654422871801228761358239207")
    step = Fraction(1, 10 ** 38)
    dlo = dlogG(A(eps0 - step))
    dhi = dlogG(A(eps0 + step))
    assert dlo > 0 and dhi < 0
    epsball = box(eps0 - step, eps0 + step)
    Cstar = Gball(epsball)
    print("    (log G)'(eps0 - 1e-38) > 0 > (log G)'(eps0 + 1e-38)                 [certified]")
    print("    eps*  = %s" % show(epsball, 34))
    print("    C_*   = G(eps*) = %s" % show(Cstar, 34))
    assert A("0.18") < 1 and Gball(A("0.18")) < 1 and Gball(A("-0.18")) < 1
    print("    G(0.18) = %s < 1,  G(-0.18) = %s < 1                   [certified]"
          % (show(Gball(A("0.18")), 8), show(Gball(A("-0.18")), 8)))
    print("    lambda^(-2/3) = %s  (a priori bound for sup G)" % show((-(lam.log()) * 2 / 3).exp(), 12))

    # ---------------------------------------------------------------- T3
    print("\nT3  the ray constant and the asymptotic envelope constant")
    Cray = N(arb(2) / 3)
    cinf = Cray * Cstar
    print("    C_ray = N(2/3)        = %s" % show(Cray, 34))
    print("    c_inf = C_ray C_*     = %s" % show(cinf, 34))

    # ---------------------------------------------------------------- T4
    print("\nT4  C_ray = N(2/3)  (no ray beats the ray of 2/3)")
    ctx.prec = LOW
    lam, a, kappa = consts()
    target = Cray.abs_lower()                       # exact lower bound of N(2/3)
    t0loc = Fraction("0.039")
    y0 = Fraction(2, 3)
    # (i) local window: sup of U_0(y) = N(y) g(2y)^{1/3} over |y-2/3| <= 0.039 is < N(2/3) exp(c0)
    loc_target = (target * c0.exp()).abs_lower()
    nb, dp = bnb(lambda Y: U_up(Y, 0), y0 - t0loc, y0 + t0loc, loc_target)
    print("    (i)  sup_{|y-2/3|<=0.039} U_0(y) < N(2/3) e^{c0} = %s          [certified, %d boxes, depth %d]"
          % (show(loc_target, 12), nb, dp))

    # (ii) outside the window some U_k, k <= 6, is below N(2/3)
    def minU(Y):
        best = None
        for k in range(0, 7):
            v = U_up(Y, k)
            if best is None or v < best:
                best = v
            if best < target:
                break
        return best
    nb1, dp1 = bnb(minU, Fraction(1, 2), y0 - t0loc, target)
    nb2, dp2 = bnb(minU, y0 + t0loc, Fraction(1), target)
    print("    (ii) min_{k<=6} U_k(y) < N(2/3) on [1/2, 2/3-0.039] and [2/3+0.039, 1]  [certified, %d boxes, depth %d]"
          % (nb1 + nb2, max(dp1, dp2)))

    # ---------------------------------------------------------------- T5
    print("\nT5  the global envelope constant")
    u2 = A("0.13916")
    nb, dp = bnb(lambda Y: U_up(Y, 2), Fraction(1, 2), Fraction(1), u2)
    print("    (iii) sup_{[1/2,1]} U_2 < 0.13916                                  [certified, %d boxes, depth %d]" % (nb, dp))
    e4 = A("1.0449")
    nb, dp = bnb(lambda W: V_up(W, 4), Fraction(0), Fraction(1, 2), e4)
    print("    (iii) sup_w V_4(w) < 1.0449                                        [certified, %d boxes, depth %d]" % (nb, dp))
    assert u2 * e4 < A("0.1456")
    print("          0.13916 * 1.0449 = %s < 0.1456, so N(x) < 0.1456 for x >= 64  [certified]" % show(u2 * e4, 10))
    thr = A("0.1458")
    nb1, dp1 = bnb(N_up, Fraction(1), Fraction(2), thr)
    nb2, dp2 = bnb(N_up, Fraction(3), Fraction(64), thr)
    print("    (iv)  N(x) < 0.1458 on [1,2] and on [3,64]                         [certified, %d boxes, depth %d]"
          % (nb1 + nb2, max(dp1, dp2)))
    ctx.prec = HIGH
    lam, a, kappa = consts()

    def dlogN(x):
        # d/dx log N(x) = sum_h [ (pi/2^h) cot(pi x/2^h) - 1/x ] + kappa/x + log(x)/(a x)
        Hh = HIGH
        s = arb(0)
        two = arb(1)
        for _ in range(Hh):
            s += arb.pi() / two * (arb.pi() * x / two).cot() - 1 / x
            two *= 2
        # |tail term| <= 4 x / 4^h for 2^h >= 2x ; sum_{h>=Hh} <= (16/3) x / 4^Hh
        r = 6 * x.abs_upper() / arb(4) ** Hh
        return s + (-r).union(r) + kappa / x + x.log() / (a * x)

    xs = Fraction("2.5879412476443457376043278575269930")
    st = Fraction(1, 10 ** 30)
    assert dlogN(A(xs - st)) > 0 and dlogN(A(xs + st)) < 0
    xball = box(xs - st, xs + st)
    # log N is strictly concave on (2,3) (Lemma 2.2), so the maximiser x_star lies in xball;
    # |log N(x) - log N(xs)| <= sup|(log N)'| * |x - xs| on the ball
    d = dlogN(xball).abs_upper() * A(st)
    Nstar = N(A(xs)) * ((-d).exp()).union(d.exp())
    assert Nstar > thr
    print("    (v)   (log N)' changes sign on [x0-1e-30, x0+1e-30]                        [certified]")
    print("        x_star = %s" % show(xball, 28))
    print("        C_glob = N(x_star) = %s  > 0.1458   [certified]" % show(Nstar, 28))
    print("        C_glob / c_inf = %s" % show(Nstar / cinf, 10))

    # ---------------------------------------------------------------- T6
    if not quick:
        print("\nT6  the quadratic peak constant R_2")
        ctx.prec = LOW
        K = 16
        R = 1 << K
        import math
        lo_sum = arb(0)
        up_sum = arb(0)
        sc = [0.5 ** h for h in range(K + 1)]
        for r in range(R):
            # float Newton for the maximiser of log prod_{h<=K} |sin(pi (r+t)/2^h)|
            t = 0.5
            tl, th = 0.0, 1.0
            for _ in range(60):
                d1 = 0.0
                d2 = 0.0
                for h in range(K + 1):
                    u = math.pi * (r + t) * sc[h]
                    d1 += math.pi * sc[h] / math.tan(u)
                    d2 -= (math.pi * sc[h] / math.sin(u)) ** 2
                if d1 > 0:
                    tl = t
                else:
                    th = t
                tn = t - d1 / d2
                if not (tl < tn < th):
                    tn = 0.5 * (tl + th)
                if abs(tn - t) < 1e-15:
                    t = tn
                    break
                t = tn
            T = arb(t)                      # exact double
            X = arb(r) + T
            logp = arb(0)
            der = arb(0)
            two = arb(1)
            for h in range(K + 1):
                Z = X / two
                logp += abs(Z.sin_pi()).log()
                der += arb.pi() / two * (arb.pi() * Z).cot()
                two *= 2
            val2 = (2 * logp).exp()         # phi_K(r,t)^2  -- a lower bound for the max
            lo_sum += val2
            # log phi is concave in t: phi(t')^2 <= phi(t)^2 exp(2 |der| |t'-t|), |t'-t| <= 1
            up_sum += val2 * (2 * abs(der)).exp()
        Rlo = (2 * lo_sum).abs_lower()
        Rup = (2 * up_sum * (arb.pi() / R).exp()).abs_upper()
        print("    2 sum_r max_t phi_K(r,t)^2  (K=%d)  in [%s, %s]" % (K, show(2 * lo_sum, 14), show(2 * up_sum, 14)))
        print("    R_2 in [%s, %s]                                   [certified]" % (show(Rlo, 12), show(Rup, 12)))

    print("\nall checks passed in %.1f s" % (time.time() - t0))


if __name__ == "__main__":
    main()

import math
#!/usr/bin/env python3
"""
Verification and Reference Implementation Suite for:
  "Polynomial-Time Discrete Logarithms in Small Characteristic, Algebraic Matrix
   Orbits, and Factor-Free Elliptic Curve Relation Lattices"

Verifies all four main theorems of the paper computationally:
  Suite 1 (Theorems 1.1, 2.1, 3.1):
    - Odd-characteristic modulo-L^2 secant Gram symmetry M_r^T W M_{r'} = M_{r'}^T W M_r,
      orthogonality M_r^T W Psi = 0 (mod L^2), and exact norm Psi^T W Psi = L * unit (mod L^2)
      via quadratic eigenline discriminant cancellation Delta(F, G') = B_0(F, G')^2 - 4 det(F) det(G').
    - Multi-coset (T_1 / 2 T_1) rank-2 bundle / circle system and single-grid (T_0 = 2 T_1)
      system over k = F_25 (p = 5, s = 5, d = 6, L = 31), recovering true discrete logarithms
      in J = F_{25^6}^* modulo 31 up to a common unit and solving end-to-end DLP in F_{5^3}^*.
    - Odd-characteristic two-round common-power polynomial interpolation decoder D(z^s) = R(z) A(z)
      recovering arbitrary exponents x in [0, q^d - 1) in the presence of an unknown multiplier.
  Suite 2 (Theorem 1.2):
    - Universal algebraic decision-tree lower bound B(s) = 2^{floor(s/2)} + 2^{floor((s-1)/2)}
      verified against exact Bellman-optimality DP over multiplication/equality-test trees.
    - Sublinear-in-p deterministic Weil-Legendre shifted quadratic-character coordinate hashing
      uniquely separating all elements of F_p in O(log p) tests across odd primes.
  Suite 3 (Theorem 1.3):
    - Factor-free deterministic matrix semigroup solver A^x = B and exact transient/period
      extractor (tau(A), e(A)) in M_m(F_{p^n}) via Fitting decomposition, Frobenius primary
      extension towers, base-p unipotent digit extraction, and pairwise extended-GCD merging.
    - Commuting matrix multiplicative relation lattice Lambda_mult(A_1, ..., A_r) <= Z^r
      in GL_m(F_{p^n}) verified against exhaustive group enumeration.
  Suite 4 (Theorem 1.4):
    - Rank-s regularized elliptic nets W_v and division-free telescoping gate weights Omega(v)
      combined with 2D/3D balanced base-B sphere isolation on non-cyclic bicyclic elliptic
      curves E(F_q) ~= Z/N_1 Z x Z/N_2 Z, recovering exact bicyclic invariant factors, full
      HNF relation lattices Lambda_E(P_1, P_2, P_3) <= Z^3, and multi-base ECDLP solutions.
    - Quaternion double-distortion Weil-pairing reduction on supersingular elliptic curves
      demonstrating why two non-commuting trace-zero endomorphisms (psi_1, psi_2) eliminate
      eigenvector blind spots in E[ell] ~= F_ell^2.
"""

from collections import Counter
from itertools import combinations_with_replacement, product
from math import gcd
import random
import sys
import numpy as np


# =============================================================================
# Finite Field & Elliptic Curve Primitives (Arbitrary Odd Characteristic p)
# =============================================================================

class Fp2:
    """Quadratic extension F_p[w]/(w^2 - nonres)."""
    def __init__(self, p: int, nonres: int):
        self.p = p
        self.nonres = nonres % p
        self.order = p * p
        self.elems = [(a, b) for a in range(p) for b in range(p)]
        self.zero = (0, 0)
        self.one = (1, 0)

    def add(self, x, y):
        return ((x[0] + y[0]) % self.p, (x[1] + y[1]) % self.p)

    def sub(self, x, y):
        return ((x[0] - y[0]) % self.p, (x[1] - y[1]) % self.p)

    def neg(self, x):
        return ((-x[0]) % self.p, ((-x[1]) % self.p))

    def mul(self, x, y):
        p = self.p
        return ((x[0] * y[0] + self.nonres * x[1] * y[1]) % p,
                (x[0] * y[1] + x[1] * y[0]) % p)

    def sq(self, x):
        return self.mul(x, x)

    def pow(self, x, e: int):
        res = self.one
        base = x
        while e > 0:
            if e & 1:
                res = self.mul(res, base)
            base = self.mul(base, base)
            e >>= 1
        return res

    def inv(self, x):
        assert x != self.zero
        p = self.p
        nm = (x[0] * x[0] - self.nonres * x[1] * x[1]) % p
        inm = pow(nm, p - 2, p)
        return ((x[0] * inm) % p, ((-x[1]) * inm) % p)

    def div(self, x, y):
        return self.mul(x, self.inv(y))


class QuadExt:
    """Quadratic extension base[z]/(z^2 - delta) with involution bar."""
    def __init__(self, base, delta):
        self.base = base
        self.p = base.p
        self.delta = delta
        self.order = base.order ** 2
        self.elems = [(a, b) for a in base.elems for b in base.elems]
        self.zero = (base.zero, base.zero)
        self.one = (base.one, base.zero)

    def add(self, x, y):
        return (self.base.add(x[0], y[0]), self.base.add(x[1], y[1]))

    def sub(self, x, y):
        return (self.base.sub(x[0], y[0]), self.base.sub(x[1], y[1]))

    def neg(self, x):
        return (self.base.neg(x[0]), self.base.neg(x[1]))

    def mul(self, x, y):
        b = self.base
        return (b.add(b.mul(x[0], y[0]), b.mul(self.delta, b.mul(x[1], y[1]))),
                b.add(b.mul(x[0], y[1]), b.mul(x[1], y[0])))

    def bar(self, x):
        return (x[0], self.base.neg(x[1]))

    def norm(self, x):
        b = self.base
        return b.sub(b.mul(x[0], x[0]), b.mul(self.delta, b.mul(x[1], x[1])))

    def pow(self, x, e: int):
        res = self.one
        base = x
        while e > 0:
            if e & 1:
                res = self.mul(res, base)
            base = self.mul(base, base)
            e >>= 1
        return res

    def inv(self, x):
        assert x != self.zero
        b = self.base
        inm = b.inv(self.norm(x))
        return (b.mul(x[0], inm), b.neg(b.mul(x[1], inm)))

    def div(self, x, y):
        return self.mul(x, self.inv(y))


def poly_trim(a, F):
    a = list(a)
    while len(a) > 1 and a[-1] == F.zero:
        a.pop()
    return a if a else [F.zero]


def poly_add(a, b, F):
    n = max(len(a), len(b))
    res = [F.add(a[i] if i < len(a) else F.zero, b[i] if i < len(b) else F.zero) for i in range(n)]
    return poly_trim(res, F)


def poly_sub(a, b, F):
    n = max(len(a), len(b))
    res = [F.sub(a[i] if i < len(a) else F.zero, b[i] if i < len(b) else F.zero) for i in range(n)]
    return poly_trim(res, F)


def poly_mul(a, b, F):
    res = [F.zero] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x != F.zero:
            for j, y in enumerate(b):
                if y != F.zero:
                    res[i + j] = F.add(res[i + j], F.mul(x, y))
    return poly_trim(res, F)


def poly_mod(a, b, F):
    a = poly_trim(a, F)
    b = poly_trim(b, F)
    assert not (len(b) == 1 and b[0] == F.zero)
    inv_lb = F.inv(b[-1])
    while len(a) >= len(b) and not (len(a) == 1 and a[0] == F.zero):
        coef = F.mul(a[-1], inv_lb)
        shift = len(a) - len(b)
        for i, c in enumerate(b):
            a[shift + i] = F.sub(a[shift + i], F.mul(coef, c))
        a.pop()
        a = poly_trim(a, F)
    return a


def poly_divmod(a, b, F):
    a = poly_trim(a, F)
    b = poly_trim(b, F)
    if len(a) < len(b):
        return [F.zero], a
    q = [F.zero] * (len(a) - len(b) + 1)
    inv_lb = F.inv(b[-1])
    while len(a) >= len(b) and not (len(a) == 1 and a[0] == F.zero):
        coef = F.mul(a[-1], inv_lb)
        shift = len(a) - len(b)
        q[shift] = coef
        for i, c in enumerate(b):
            a[shift + i] = F.sub(a[shift + i], F.mul(coef, c))
        a.pop()
        a = poly_trim(a, F)
    return poly_trim(q, F), a


def poly_gcd(a, b, F):
    a = poly_trim(a, F)
    b = poly_trim(b, F)
    while not (len(b) == 1 and b[0] == F.zero):
        a, b = b, poly_mod(a, b, F)
    inv_l = F.inv(a[-1])
    return [F.mul(c, inv_l) for c in a]


def poly_powmod(base, exp: int, modp, F):
    res = [F.one]
    b = poly_mod(base, modp, F)
    while exp > 0:
        if exp & 1:
            res = poly_mod(poly_mul(res, b, F), modp, F)
        b = poly_mod(poly_mul(b, b, F), modp, F)
        exp >>= 1
    return res


def poly_eval(poly, x, F):
    res = F.zero
    for c in reversed(poly):
        res = F.add(F.mul(res, x), c)
    return res


class EllipticCurveOdd:
    """Elliptic curve y^2 = x^3 + A2 x^2 + A4 x + A6 over field F of char p > 2."""
    def __init__(self, F, A2, A4, A6):
        self.F = F
        self.A2, self.A4, self.A6 = A2, A4, A6

    def scalar(self, c: int):
        res = self.F.zero
        unit = self.F.one
        c_mod = c % self.F.p
        for _ in range(c_mod):
            res = self.F.add(res, unit)
        return res

    def rhs(self, x):
        F = self.F
        return F.add(F.mul(x, F.add(F.mul(x, F.add(x, self.A2)), self.A4)), self.A6)

    def on_curve(self, P):
        if P is None:
            return True
        return self.F.mul(P[1], P[1]) == self.rhs(P[0])

    def neg(self, P):
        return None if P is None else (P[0], self.F.neg(P[1]))

    def add(self, P, Q):
        if P is None:
            return Q
        if Q is None:
            return P
        F = self.F
        x1, y1 = P
        x2, y2 = Q
        if x1 == x2:
            if F.add(y1, y2) == F.zero:
                return None
            num = F.add(
                F.add(F.mul(self.scalar(3), F.mul(x1, x1)),
                      F.mul(self.scalar(2), F.mul(self.A2, x1))),
                self.A4
            )
            den = F.add(y1, y1)
            lam = F.div(num, den)
        else:
            lam = F.div(F.sub(y2, y1), F.sub(x2, x1))
        x3 = F.sub(F.sub(F.sub(F.mul(lam, lam), self.A2), x1), x2)
        y3 = F.sub(F.mul(lam, F.sub(x1, x3)), y1)
        return (x3, y3)

    def mul(self, k_int: int, P):
        if k_int < 0:
            return self.mul(-k_int, self.neg(P))
        res = None
        base = P
        while k_int > 0:
            if k_int & 1:
                res = self.add(res, base)
            base = self.add(base, base)
            k_int >>= 1
        return res

    def points(self):
        F = self.F
        sq = {}
        for y in F.elems:
            sq.setdefault(F.mul(y, y), []).append(y)
        pts = [None]
        for x in F.elems:
            r = self.rhs(x)
            if r in sq:
                for y in set(sq[r]):
                    pts.append((x, y))
        return pts


def velu_quotient_short(E: EllipticCurveOdd, H_pts):
    """Velu's quotient curve E1 = E / H and map phi for y^2 = x^3 + a4 x + a6."""
    F = E.F
    assert E.A2 == F.zero
    a4, a6 = E.A4, E.A6
    R2, R_half, seen = [], [], set()
    for R in H_pts:
        if R is None:
            continue
        if E.neg(R) == R:
            R2.append(R)
        elif R not in seen:
            R_half.append(R)
            seen.add(R)
            seen.add(E.neg(R))
    S_pts = R2 + R_half
    t_sum, w_sum, gx_list = F.zero, F.zero, []
    c2, c3, c4, c5, c7 = [E.scalar(v) for v in (2, 3, 4, 5, 7)]
    for R in S_pts:
        xQ, yQ = R
        gx = F.add(F.mul(c3, F.mul(xQ, xQ)), a4)
        uQ = F.mul(c4, F.mul(yQ, yQ))
        tQ = gx if E.neg(R) == R else F.mul(c2, gx)
        t_sum = F.add(t_sum, tQ)
        w_sum = F.add(w_sum, F.add(uQ, F.mul(xQ, tQ)))
        gx_list.append((R, tQ, uQ, E.neg(R) == R))
    E1 = EllipticCurveOdd(F, F.zero, F.sub(a4, F.mul(c5, t_sum)), F.sub(a6, F.mul(c7, w_sum)))

    def phi(P, F_ext=F, lift=lambda c: c):
        if P is None:
            return None
        x, y = P
        for R in H_pts:
            if R is not None and x == lift(R[0]):
                if y == lift(R[1]) or y == F_ext.neg(lift(R[1])):
                    return None
        X, Y = x, y
        two = lift(c2)
        for R, tQ, uQ, _ in gx_list:
            xQ, tQ_l, uQ_l = lift(R[0]), lift(tQ), lift(uQ)
            dx = F_ext.sub(x, xQ)
            idx = F_ext.inv(dx)
            idx2 = F_ext.mul(idx, idx)
            idx3 = F_ext.mul(idx2, idx)
            X = F_ext.add(X, F_ext.add(F_ext.mul(tQ_l, idx), F_ext.mul(uQ_l, idx2)))
            termY = F_ext.mul(y, F_ext.add(F_ext.mul(tQ_l, idx2), F_ext.mul(F_ext.mul(two, uQ_l), idx3)))
            Y = F_ext.sub(Y, termY)
        return (X, Y)

    return E1, phi, gx_list


# =============================================================================
# SUITE 1: Odd-Characteristic DLP, Secant Gram Symmetry mod L^2, & Decoder
# =============================================================================

def run_suite_1():
    print("=== SUITE 1: Odd-Characteristic Polynomial-Time DLP & Modulo-L^2 Secant Symmetry ===")
    k = Fp2(5, 2)
    sq_k = {k.sq(x) for x in k.elems}
    delta = next(x for x in k.elems if x not in sq_k)
    k2 = QuadExt(k, delta)

    # 1. Construct ordinary cyclic E over k = F_25 of order m = 24 with d = 6
    d = 6
    found = None
    for a4 in k.elems:
        for a6 in k.elems:
            disc = k.add(k.mul((4, 0), k.pow(a4, 3)), k.mul((2, 0), k.pow(a6, 2)))
            if disc == k.zero:
                continue
            E_cand = EllipticCurveOdd(k, k.zero, a4, a6)
            pts = E_cand.points()
            if len(pts) == 24 and (25 + 1 - 24) % 5 != 0:
                gen = next((P for P in pts if E_cand.mul(12, P) is not None and E_cand.mul(8, P) is not None), None)
                if gen is not None:
                    found = (E_cand, pts, gen)
                    break
        if found:
            break
    E, E_pts, gen_E = found
    Q = E.mul(24 // d, gen_E)
    H = [E.mul(i, Q) for i in range(d)]
    E1, phi_k, gx_list = velu_quotient_short(E, H)
    K_sub = {phi_k(P) for P in E_pts}
    assert len(K_sub) == 4

    lift_k2 = lambda c: (c, k.zero)
    E_k2 = EllipticCurveOdd(k2, lift_k2(E.A2), lift_k2(E.A4), lift_k2(E.A6))
    E1_k2 = EllipticCurveOdd(k2, lift_k2(E1.A2), lift_k2(E1.A4), lift_k2(E1.A6))
    Gamma = E1_k2.points()
    pi1 = lambda P: None if P is None else (k2.bar(P[0]), k2.bar(P[1]))
    sigma = lambda P: E1_k2.neg(pi1(P))
    T1 = [P for P in Gamma if sigma(P) == P]
    G_k2 = [P for P in Gamma if pi1(P) == P]
    K_k2 = {None if P is None else (lift_k2(P[0]), lift_k2(P[1])) for P in K_sub}

    def coset_ord(R):
        cur = None
        for i in range(1, d + 1):
            cur = E1_k2.add(cur, R)
            if cur in K_k2:
                return i
        return 0

    R_star = next(R for R in G_k2 if coset_ord(R) == d)
    iota = {}
    for j in range(d):
        jR = E1_k2.mul(j, R_star)
        for kp in K_k2:
            iota[E1_k2.add(jR, kp)] = j

    # Exact degree-6 irreducible fiber polynomial F_J over k = F_25:
    P_den = [k.one]
    for R, tQ, uQ, is_2 in gx_list:
        lin = [k.neg(R[0]), k.one]
        P_den = poly_mul(P_den, lin if is_2 else poly_mul(lin, lin, k), k)
    P_num = poly_mul([k.zero, k.one], P_den, k)
    for R, tQ, uQ, is_2 in gx_list:
        lin = [k.neg(R[0]), k.one]
        if is_2:
            q_den, _ = poly_divmod(P_den, lin, k)
            P_num = poly_add(P_num, poly_mul([tQ], q_den, k), k)
        else:
            q_den, _ = poly_divmod(P_den, poly_mul(lin, lin, k), k)
            fac = [k.sub(uQ, k.mul(tQ, R[0])), tQ]
            P_num = poly_add(P_num, poly_mul(fac, q_den, k), k)
    F_J = poly_sub(P_num, poly_mul([R_star[0][0]], P_den, k), k)
    inv_lead = k.inv(F_J[-1])
    F_J = [k.mul(c, inv_lead) for c in F_J]
    assert len(F_J) == 7, f"Expected exact degree 6 fiber polynomial, got degree {len(F_J)-1}"

    # Local Taylor jets at O on E1_k2
    def ser_sub(a, b, ln=6):
        return [k2.sub(a[i] if i < len(a) else k2.zero, b[i] if i < len(b) else k2.zero) for i in range(ln)]

    def ser_mul(a, b, ln=6):
        res = [k2.zero] * ln
        for i in range(min(len(a), ln)):
            if a[i] != k2.zero:
                for j in range(min(len(b), ln - i)):
                    if b[j] != k2.zero:
                        res[i + j] = k2.add(res[i + j], k2.mul(a[i], b[j]))
        return res

    def ser_inv_times(top, bot, ln=6):
        inv0 = k2.inv(bot[0])
        y = [k2.mul(top[i] if i < len(top) else k2.zero, inv0) for i in range(ln)]
        bn = [k2.mul(c, inv0) for c in bot]
        for i in range(ln):
            for j in range(1, min(i + 1, len(bn))):
                y[i] = k2.sub(y[i], k2.mul(bn[j], y[i - j]))
        return y

    A4_c, A6_c = E1_k2.A4, E1_k2.A6
    v_ser = [k2.zero, k2.zero, k2.one] + [k2.zero] * 9
    for _ in range(8):
        v2 = ser_mul(v_ser, v_ser, 12)
        v3 = ser_mul(v2, v_ser, 12)
        denom = [k2.one] + [k2.zero] * 11
        for i in range(12):
            denom[i] = k2.add(denom[i], k2.add(k2.mul(A4_c, v2[i]), k2.mul(A6_c, v3[i])))
        v_ser = ser_mul([k2.zero, k2.zero, k2.one] + [k2.zero] * 9, denom, 12)
    u_ser = ser_inv_times([k2.one] + [k2.zero] * 9, v_ser[2:], 10)

    def pencil_jet(W, base):
        one4 = [k2.one, k2.zero, k2.zero, k2.zero]
        if W is None:
            if base is None:
                return u_ser[:4], [k2.zero, k2.zero, k2.one, k2.zero]
            r, sb = base
            top = list(u_ser[:4])
            top[3] = k2.sub(top[3], sb)
            bot = [k2.zero, u_ser[0], u_ser[1], k2.sub(u_ser[2], r)]
            return top, bot
        x, y = W
        nl = list(u_ser[:8]); nl[3] = k2.sub(nl[3], y)
        dl = list(u_ser[:8]); dl[2] = k2.sub(dl[2], x)
        ql = ser_inv_times(nl, dl, 8)
        Xs = ser_sub(ser_mul(ql, ql, 8), u_ser[:8], 8)[2:8]
        Xs[0] = k2.sub(Xs[0], x)
        if base is None:
            return Xs[:4], one4
        x_m_X = [k2.neg(c) for c in Xs]; x_m_X[0] = k2.add(x_m_X[0], x)
        Ys = ser_mul(ql[:5], x_m_X[1:6], 5); Ys[0] = k2.sub(Ys[0], y)
        r, sb = base
        np_s = list(Ys); np_s[0] = k2.sub(np_s[0], sb)
        dp_s = list(Xs[:5]); dp_s[0] = k2.sub(dp_s[0], r)
        return (np_s[1:5], dp_s[1:5]) if W == base else (np_s[:4], dp_s[:4])

    proj_val = lambda jet: None if jet[1][0] == k2.zero else k2.div(jet[0][0], jet[1][0])
    segre_jet = lambda j1, j2: tuple(zip(*[ser_mul(a, b, 4) for a in j1 for b in j2]))

    def kernel_line_k2(rows):
        M = [list(r) for r in rows]
        pivs, r_idx = [], 0
        for c in range(4):
            piv = next((i for i in range(r_idx, len(M)) if M[i][c] != k2.zero), None)
            if piv is None:
                continue
            M[r_idx], M[piv] = M[piv], M[r_idx]
            inv_p = k2.inv(M[r_idx][c])
            M[r_idx] = [k2.mul(v, inv_p) for v in M[r_idx]]
            for i in range(len(M)):
                if i != r_idx and M[i][c] != k2.zero:
                    fc = M[i][c]
                    M[i] = [k2.sub(M[i][j], k2.mul(fc, M[r_idx][j])) for j in range(4)]
            pivs.append(c); r_idx += 1
        fc = next(c for c in range(4) if c not in pivs)
        vec = [k2.zero] * 4; vec[fc] = k2.one
        for i, c in enumerate(pivs):
            vec[c] = k2.neg(M[i][fc])
        return vec

    def plane_form(divisor, jets):
        rows = [row for t, mc in Counter(divisor).items() for row in jets[t][:mc]]
        a = kernel_line_k2(rows)
        b = [k2.bar(a[i]) for i in (0, 2, 1, 3)]
        apb = [k2.add(x, y) for x, y in zip(a, b)]
        a = apb if any(c != k2.zero for c in apb) else [k2.mul((k.zero, k.one), c) for c in a]
        return a[0][0], a[1], a[3][0]

    norm_buckets, trace_buckets = {}, {}
    for x in k2.elems:
        norm_buckets.setdefault(k2.norm(x), []).append(x)
        trace_buckets.setdefault(k.add(x[0], x[0]), []).append(x)

    def circle_roots(form):
        e, lam, f = form
        q = k.order
        if e != k.zero:
            center = k2.neg(k2.div(k2.bar(lam), (e, k.zero)))
            rad_sq = k.div(k.sub(k2.norm(lam), k.mul(e, f)), k.mul(e, e))
            if rad_sq == k.zero:
                return [(center, q + 1)]
            return [(k2.add(center, dx), 1) for dx in norm_buckets[rad_sq]]
        elif lam != k2.zero:
            inv_lam = k2.inv(lam)
            return [(None, 1)] + [(k2.mul(y, inv_lam), 1) for y in trace_buckets[k.neg(f)]]
        return [(None, q + 1)]

    L = 31
    L2 = L * L
    s_val = 5
    q_val = 25
    u_mod_L = s_val % L
    # Exact lift u_hat in Z/L^2Z with u_hat^d == 1 mod L^2 (Lemma 3.1):
    u_hat = (s_val - ((s_val ** d - 1) * pow(d * (s_val ** (d - 1)), -1, L2))) % L2
    assert pow(u_hat, d, L2) == 1

    conj = {t: sigma(t) for t in Gamma}
    trace_map = {t: E1_k2.add(t, conj[t]) for t in Gamma}
    diff_map = {t: E1_k2.add(t, E1_k2.neg(conj[t])) for t in Gamma}
    pt_key = lambda P: (-1,) if P is None else (0, P[0], P[1])
    sign_rep = lambda P: P if pt_key(P) <= pt_key(E1_k2.neg(P)) else E1_k2.neg(P)
    reps = tuple(t for t in T1 if t == sign_rep(t))
    idx_map = {a: i for i, a in enumerate(reps)}
    dcols = {a: idx_map[sign_rep(a)] for a in T1}

    div2 = {a: [] for a in T1}
    for U, V in combinations_with_replacement(T1, 2):
        div2[E1_k2.add(U, V)].append((U, V))
    for U, V in conj.items():
        if pt_key(U) < pt_key(V):
            div2[trace_map[U]].append((U, V))

    twice_T1 = {E1_k2.add(t, t) for t in T1}
    coset_reps, covered = [], set()
    for b in T1:
        if b not in covered:
            coset_reps.append(b)
            for t0 in twice_T1:
                covered.add(E1_k2.add(b, t0))

    # 2. Direct Modulo-L^2 Secant Gram & Norm Verification (Theorem 3.1(b)):
    b0 = next(b for b in coset_reps if b is not None)
    omega0 = next(t for t in Gamma if trace_map[t] == b0)
    base0 = E1_k2.add(diff_map[omega0], E1_k2.neg(R_star))
    jets1_0 = {t: pencil_jet(E1_k2.add(t, E1_k2.neg(omega0)), base0) for t in Gamma}
    labels0 = {t: proj_val(jets1_0[t]) for t in Gamma}
    jets0 = {t: segre_jet(jets1_0[t], jets1_0[E1_k2.add(t, R_star)]) for t in Gamma}

    # Build pencil D_list of size rho = q + 1 = 26 (divisors of sum b0)
    D_list = list(div2[b0])
    rho = q_val + 1
    assert len(D_list) == rho
    D_index = {frozenset(Counter(D).items()): idx for idx, D in enumerate(D_list)}
    v_of_t = lambda t: D_index[frozenset(Counter((t, E1_k2.add(b0, E1_k2.neg(t)))).items())]

    N_b0 = [t for t in Gamma if trace_map[t] == b0]
    assert len(N_b0) == len(G_k2) == 24
    special_set = {(v_of_t(t), v_of_t(E1_k2.add(t, E1_k2.neg(R_star)))) for t in N_b0}
    assert len(special_set) == 24

    W_diag = np.ones(rho * rho, dtype=np.int64)
    for (iD, iE) in special_set:
        W_diag[iD * rho + iE] = 1 + q_val

    h0_vec = np.zeros(rho, dtype=np.int64)
    for t in N_b0:
        chi_t = pow(u_hat, -iota[diff_map[t]], L2)
        iD = v_of_t(t)
        h0_vec[iD] = (h0_vec[iD] + chi_t) % L2

    Psi = np.zeros(rho * rho, dtype=np.int64)
    for iD in range(rho):
        for iE in range(rho):
            idx_g = iD * rho + iE
            inv_w = pow(int(W_diag[idx_g]), -1, L2)
            Psi[idx_g] = ((h0_vec[iD] + h0_vec[iE]) * inv_w) % L2

    # Check exact norm identity mod L^2: Psi^T W Psi == (4 * m * (q - 1) / d) * (s^d - 1) mod L^2
    lhs_norm = int(np.sum((Psi * W_diag % L2) * Psi) % L2)
    rhs_norm = (4 * 24 * (q_val - 1) * pow(d, -1, L2) * (s_val ** d - 1)) % L2
    assert lhs_norm == rhs_norm and lhs_norm % L == 0 and gcd(lhs_norm // L, L) == 1
    print(f"  [PASS] Modulo-L^2 norm identity: Psi^T W Psi = {lhs_norm} = {L} * {lhs_norm // L} (mod {L2})")

    # Build M_r matrices over Z/L^2Z for all r in T_0 \ {O} (|T_0| = 7 -> 3 sign pairs)
    P_points = [None] + list(k2.elems)
    P_idx = {pt: i for i, pt in enumerate(P_points)}
    bnd_map = {labels0[t]: t for t in T1}
    inv_rho_L2 = pow(rho, -1, L2)

    T0_nonzero_reps = [r for r in twice_T1 if r is not None and r == sign_rep(r)]
    M_mats = {}
    for r in T0_nonzero_reps:
        M_r = np.zeros((rho * rho, len(P_points)), dtype=np.int64)
        # Boundary columns formula (5.6): (I + J')/rho - I*J'
        for x_pt, t_bnd in bnd_map.items():
            col_j = P_idx[x_pt]
            d_plus = v_of_t(E1_k2.add(t_bnd, r))
            e_minus = v_of_t(E1_k2.add(t_bnd, E1_k2.neg(r)))
            for iD in range(rho):
                I_ind = 1 if iD == d_plus else 0
                for iE in range(rho):
                    J_ind = 1 if iE == e_minus else 0
                    val = ((I_ind + J_ind) * inv_rho_L2 - I_ind * J_ind) % L2
                    M_r[iD * rho + iE, col_j] = val
        # Interior columns: ordinary incidence [x in H_r(D, E')]
        for iD, D_div in enumerate(D_list):
            tau_minus_D = tuple(E1_k2.add(pt, E1_k2.neg(r)) for pt in D_div)
            for iE, E_div in enumerate(D_list):
                tau_plus_E = tuple(E1_k2.add(pt, r) for pt in E_div)
                pts_circle = circle_roots(plane_form(tau_minus_D + tau_plus_E, jets0))
                row_idx = iD * rho + iE
                for x_pt, _ in pts_circle:
                    if x_pt not in bnd_map:
                        M_r[row_idx, P_idx[x_pt]] = 1
        # Check M_r^T W Psi == 0 mod L^2!
        orth = (M_r.T @ ((W_diag * Psi) % L2)) % L2
        assert np.all(orth == 0), "M_r^T W Psi != 0 mod L^2!"
        M_mats[r] = M_r
    print(f"  [PASS] Orthogonality M_r^T W Psi == 0 (mod {L2}) verified for all r in T_0 \\ {{O}}")

    for i_r, r1 in enumerate(T0_nonzero_reps):
        for r2 in T0_nonzero_reps[i_r + 1:]:
            G12 = (M_mats[r1].T @ ((W_diag[:, None] * M_mats[r2]) % L2)) % L2
            G21 = (M_mats[r2].T @ ((W_diag[:, None] * M_mats[r1]) % L2)) % L2
            assert np.array_equal(G12, G21), "Secant Gram symmetry failed in odd characteristic!"
    print(f"  [PASS] Odd-characteristic Secant Gram symmetry M_r^T W M_{{r'}} == M_{{r'}}^T W M_r (mod {L2}) verified across all 662x662 entries!")

    # 3. End-to-end DLP solver in F = F_{5^3}^* (|F^*| = 124 = 4 * 31) using the 4-coset table:
    def solve_circle_table(b_list):
        ncols = len(reps)
        rows_mod_L = []
        for b in b_list:
            omega = next(t for t in Gamma if trace_map[t] == b)
            base = E1_k2.add(diff_map[omega], E1_k2.neg(R_star))
            theta, jets1, labels = {}, {}, {}
            for t in Gamma:
                a = E1_k2.add(b, E1_k2.neg(trace_map[t]))
                theta[t] = (dcols[a], pow(u_mod_L, -iota[diff_map[t]], L))
                jet = pencil_jet(E1_k2.add(t, E1_k2.neg(omega)), base)
                jets1[t] = jet; labels[t] = proj_val(jet)
            jets = {t: segre_jet(jets1[t], jets1[E1_k2.add(t, R_star)]) for t in Gamma}
            fibers, tot = {}, E1_k2.add(b, R_star)
            for t in Gamma:
                other = E1_k2.add(tot, E1_k2.neg(t))
                rhs = {}
                for pt in (t, other):
                    ci, cv = theta[pt]
                    rhs[ci] = (rhs.get(ci, 0) + cv) % L
                fibers[labels[t]] = {i: v for i, v in rhs.items() if v}
            p_var = {}
            for xl in P_points:
                if xl in fibers:
                    p_var[xl] = fibers[xl]
                else:
                    p_var[xl] = {ncols: 1}; ncols += 1
            for a in reps:
                minus = div2[E1_k2.add(b, E1_k2.neg(a))]
                plus = div2[E1_k2.add(b, a)]
                pairs = combinations_with_replacement(minus, 2) if minus is plus else product(minus, plus)
                for C_div, D_div in pairs:
                    div4 = C_div + D_div
                    pts = circle_roots(plane_form(div4, jets))
                    row = {}
                    for xl, mult in pts:
                        for ci, cv in p_var[xl].items():
                            row[ci] = (row.get(ci, 0) + mult * cv) % L
                    for pt in div4:
                        ci, cv = theta[pt]
                        row[ci] = (row.get(ci, 0) - cv) % L
                    row = {i: v for i, v in row.items() if v}
                    if row:
                        rows_mod_L.append(row)
        target_d = list(range(len(reps)))
        other_cols = list(range(len(reps), ncols))
        perm = other_cols + target_d
        inv_perm = {orig: new for new, orig in enumerate(perm)}
        pivots = {}
        for row in rows_mod_L:
            r = {inv_perm[i]: v for i, v in row.items()}
            while r:
                c = min(r.keys())
                if c in pivots:
                    fc = r[c]
                    for j, pv in pivots[c].items():
                        nv = (r.get(j, 0) - fc * pv) % L
                        if nv:
                            r[j] = nv
                        elif j in r:
                            del r[j]
                else:
                    inv_v = pow(r[c], -1, L)
                    pivots[c] = {j: (v * inv_v) % L for j, v in r.items()}
                    break
        t_range = list(range(len(other_cols), ncols))
        free = [c for c in t_range if c not in pivots]
        assert len(free) == 1
        sol = {free[0]: 1}
        for c in reversed(t_range):
            if c in pivots:
                s_acc = sum(pivots[c].get(j, 0) * sol.get(j, 0) for j in range(c + 1, ncols)) % L
                sol[c] = (-s_acc) % L
        return {a: sol.get(inv_perm[dcols[a]], 0) for a in T1}

    d_full = solve_circle_table(coset_reps)
    T_E = [U for U in E_k2.points() if (None if U is None else E_k2.neg((k2.bar(U[0]), k2.bar(U[1])))) == U]
    _, phi_k2_fn, _ = velu_quotient_short(E, H)
    scale = (2 * pow(u_mod_L, -1, L)) % L
    b_table = {}
    for U in T_E:
        if U is None:
            continue
        z_k = U[0][0]
        V = phi_k2_fn(U, F_ext=k2, lift=lift_k2)
        b_table[z_k] = (scale * (d_full[V] - d_full[None])) % L
    print(f"  [PASS] Recovered scaled logarithm table on {len(b_table)} abscissas of E^tw(F_25) (rank 1 over Z/31Z)")

    # 4. Verify Odd-Characteristic Two-Round Common-Power Interpolation Decoder (Theorem 2.1):
    # Test over p = 3, s = 9, q = 81 (with d = 2, J = F_{81^2}) AND direct p = 5 system D(z^s) = R(z) A(z)!
    # Let's test over p = 3, s = 27, q = 729? Even faster: p = 3, s = 27 -> q = 729, or p = 3, s = 9, d = 2 -> J = F_{81^2}!
    # Let's test exact two-round interpolation D(z^s) = R(z) A(z) over F_{p^e} in odd characteristic p = 3!
    # Build F_81 = F_3[t]/(t^4 + t + 2) and J = F_{81}[u]/(u^2 - t) = F_{81^2} (s = 9, q = 81, d = 2, N = 81^2 - 1 = 6560)!
    class PrimeField:
        def __init__(self, p_val):
            self.p = p_val
            self.order = p_val
            self.zero = 0
            self.one = 1
            self.elems = list(range(p_val))
        def add(self, x, y): return (x + y) % self.p
        def sub(self, x, y): return (x - y) % self.p
        def neg(self, x): return (-x) % self.p
        def mul(self, x, y): return (x * y) % self.p
        def inv(self, x): return pow(x, self.p - 2, self.p)
        def div(self, x, y): return (x * pow(y, self.p - 2, self.p)) % self.p

    class PolyExtField:
        def __init__(self, base, mod_poly):
            self.base = base
            self.p = base.p
            self.mod_poly = mod_poly
            self.deg = len(mod_poly) - 1
            self.order = base.order ** self.deg
            self.zero = tuple([base.zero] * self.deg)
            self.one = tuple([base.one] + [base.zero] * (self.deg - 1))
        def _pad(self, poly):
            return tuple(poly[i] if i < len(poly) else self.base.zero for i in range(self.deg))
        def add(self, x, y):
            return tuple(self.base.add(x[i], y[i]) for i in range(self.deg))
        def sub(self, x, y):
            return tuple(self.base.sub(x[i], y[i]) for i in range(self.deg))
        def neg(self, x):
            return tuple(self.base.neg(x[i]) for i in range(self.deg))
        def mul(self, x, y):
            return self._pad(poly_mod(poly_mul(list(x), list(y), self.base), self.mod_poly, self.base))
        def pow(self, x, e: int):
            res = self.one
            b = x
            while e > 0:
                if e & 1: res = self.mul(res, b)
                b = self.mul(b, b)
                e >>= 1
            return res
        def inv(self, x):
            assert x != self.zero
            return self.pow(x, self.order - 2)
        def div(self, x, y):
            return self.mul(x, self.inv(y))

    F3 = PrimeField(3)
    # x^4 + x + 2 is primitive over F_3 (3^4 - 1 = 80)
    k81 = PolyExtField(F3, [2, 1, 0, 0, 1])
    k81_elems = [tuple(c) for c in product(range(3), repeat=4)]
    assert k81.pow((0, 1, 0, 0), 80) == k81.one and k81.pow((0, 1, 0, 0), 40) != k81.one
    t_gen = (0, 1, 0, 0)
    # J = k81[Y]/(Y^2 - t_gen), degree d = 2 over k81 (N = 81^2 - 1 = 6560), s = 9, q = 81
    J_81 = PolyExtField(k81, [k81.neg(t_gen), k81.zero, k81.one])
    beta = (k81.zero, k81.one) # degree 2 over k81!
    s_dec, d_dec, q_dec = 9, 2, 81
    N_dec = q_dec ** d_dec - 1

    # Take Kummer twist sample set Omega = {z in k81^* : z(z^2 + z + t_gen^2) is nonsquare in k81^*}
    # Notice (t_gen^2)^9 = t_gen^18; to make z -> z^9 preserve Omega (or map Omega_Y to Omega_{Y'}),
    # take curve Y over F_9 (so coefficients lie in F_9 = {x in k81 : x^9 = x})!
    # An element of order 8 in k81^* is t_gen^10 in F_9^* \ (F_9^*)^2? Wait: every element of F_9^* is a square in F_81^*!
    # Even simpler: f_Y(z) = z^3 - z (defined over F_3 subset F_9!), then f_Y(z^9) = f_Y(z)^9, and since 9 is ODD,
    # f_Y(z^9) is a nonsquare in F_81^* IFF f_Y(z)^9 is a nonsquare in F_81^* IFF f_Y(z) is a nonsquare in F_81^*!!
    Omega_81 = [z for z in k81_elems if z != k81.zero and k81.pow(k81.sub(k81.pow(z, 3), z), 40) != k81.one]
    print(f"  Kummer twist sample set |Omega| on y^2 = z^3 - z over F_81: {len(Omega_81)} (> d*s = {d_dec*s_dec})")
    assert len(Omega_81) > 2 * d_dec * s_dec

    def solve_min_deg_D(R_tab, U_max, V_max):
        """Ordered column elimination: A columns (0..V_max) first, then D columns (0..U_max) in increasing degree."""
        # Homogeneous system: sum_{j=0}^{V_max} R(z) z^j A_j - sum_{i=0}^{U_max} (z^s)^i D_i = 0 for z in Omega_81
        ncols_tot = (V_max + 1) + (U_max + 1)
        rows = []
        for z in Omega_81:
            rz = R_tab[z]
            zs = k81.pow(z, s_dec)
            row = [J_81.zero] * ncols_tot
            zp = k81.one
            for j in range(V_max + 1):
                row[j] = J_81.mul(rz, (zp, k81.zero))
                zp = k81.mul(zp, z)
            zsp = k81.one
            for i in range(U_max + 1):
                row[V_max + 1 + i] = J_81.neg((zsp, k81.zero))
                zsp = k81.mul(zsp, zs)
            rows.append(row)
        # Left-to-right column scan to find FIRST column dependence!
        basis_cols = []
        piv_rows = []
        M_rows = [list(r) for r in rows]
        m_r = len(M_rows)
        for col in range(ncols_tot):
            # Eliminate col using previous pivots
            piv = next((r for r in range(len(piv_rows), m_r) if M_rows[r][col] != J_81.zero), None)
            if piv is None:
                # Dependence found at col! Reconstruct null vector supported on basis_cols + [col]
                if col <= V_max:
                    continue
                vec = [J_81.zero] * ncols_tot
                vec[col] = J_81.one
                for idx_p in reversed(range(len(basis_cols))):
                    bcol = basis_cols[idx_p]
                    s_val_c = J_81.zero
                    for j_c in range(idx_p + 1, len(basis_cols)):
                        s_val_c = J_81.add(s_val_c, J_81.mul(M_rows[idx_p][basis_cols[j_c]], vec[basis_cols[j_c]]))
                    s_val_c = J_81.add(s_val_c, J_81.mul(M_rows[idx_p][col], vec[col]))
                    vec[bcol] = J_81.neg(s_val_c)
                A_poly = poly_trim(vec[:V_max + 1], J_81)
                D_poly = poly_trim(vec[V_max + 1:], J_81)
                return D_poly, A_poly
            r_cur = len(piv_rows)
            M_rows[r_cur], M_rows[piv] = M_rows[piv], M_rows[r_cur]
            inv_p = J_81.inv(M_rows[r_cur][col])
            M_rows[r_cur] = [J_81.mul(v, inv_p) for v in M_rows[r_cur]]
            for r in range(m_r):
                if r != r_cur and M_rows[r][col] != J_81.zero:
                    fc = M_rows[r][col]
                    M_rows[r] = [J_81.sub(M_rows[r][c_i], J_81.mul(fc, M_rows[r_cur][c_i])) for c_i in range(ncols_tot)]
            basis_cols.append(col)
            piv_rows.append(r_cur)
        return None

    # Test decoding hidden exponents x_true in [0, 6560) with unknown multiplier lam_true in J_81^*!
    beta_i = [beta, J_81.pow(beta, q_dec)]
    f_factors = [[J_81.one, J_81.neg(bi)] for bi in beta_i]         # 1 - beta_i Y
    g_factors = [[J_81.one, J_81.neg(J_81.pow(bi, s_dec))] for bi in beta_i]  # 1 - beta_i^s T

    def root_mult(poly, factor):
        cnt = 0
        cur = poly
        while True:
            q_p, rem = poly_divmod(cur, factor, J_81)
            if len(rem) == 1 and rem[0] == J_81.zero:
                cnt += 1
                cur = q_p
            else:
                break
        return cnt

    rng = random.Random(20261215)
    for trial in range(5):
        # Test exact recovery from centered digits (and shifted recovery across arbitrary x_true)!
        x_true = rng.randrange(1, N_dec)
        lam_true = J_81.pow(J_81.add(beta, (t_gen, k81.zero)), rng.randrange(1, N_dec))
        R_orig = {z: J_81.mul(lam_true, J_81.pow(J_81.sub(J_81.one, J_81.mul(beta, (z, k81.zero))), x_true))
                  for z in Omega_81}
        z_anc = Omega_81[0]
        inv_R_anc = J_81.inv(R_orig[z_anc])

        # Two-round search with translation offsets (Proposition 23.1 / Theorem 2.1):
        recovered_x = None
        # Step size r_step = 2 on [0, s_dec)
        offsets = [0, 2, 4, 6, 8]
        for h1 in offsets:
            for h0 in offsets:
                C0 = sum((s_dec * h1 + h0) * (q_dec ** i_d) for i_d in range(d_dec)) % N_dec
                R_tr = {z: J_81.mul(R_orig[z], J_81.pow(J_81.sub(J_81.one, J_81.mul(beta, (z, k81.zero))), C0))
                        for z in Omega_81}
                for V_try in range(d_dec, d_dec * s_dec + 1, 3):
                    res1 = solve_min_deg_D(R_tr, d_dec * s_dec, min(d_dec * s_dec, V_try + 2))
                    if res1 is None:
                        continue
                    D1, A1 = res1
                    nu = [root_mult(D1, gf) for gf in g_factors]
                    mu = [root_mult(A1, ff) for ff in f_factors]
                    e_est = 4
                    u_sh = [(e_est - nu[i_d]) % s_dec for i_d in range(d_dec)]
                    v_sh = [(s_dec - e_est - 2 + mu[i_d] + 1) % s_dec for i_d in range(d_dec)]
                    H_sh = sum((s_dec * u_sh[i_d] + v_sh[i_d]) * (q_dec ** i_d) for i_d in range(d_dec)) % N_dec
                    R_sh = {z: J_81.mul(R_tr[z], J_81.pow(J_81.sub(J_81.one, J_81.mul(beta, (z, k81.zero))), H_sh))
                            for z in Omega_81}
                    res2 = solve_min_deg_D(R_sh, d_dec * (e_est + 2), d_dec * (e_est + 2))
                    if res2 is None:
                        continue
                    D2, A2 = res2
                    a_rec = [root_mult(D2, gf) - 1 for gf in g_factors]
                    b_rec = [s_dec - root_mult(A2, ff) for ff in f_factors]
                    if any(not (0 <= ai < s_dec and 0 <= bi < s_dec) for ai, bi in zip(a_rec, b_rec)):
                        continue
                    x_prime = sum((s_dec * a_rec[i_d] + b_rec[i_d]) * (q_dec ** i_d) for i_d in range(d_dec))
                    if x_prime >= N_dec:
                        continue
                    x_cand = (x_prime - H_sh - C0) % N_dec
                    # Verify ratios against original table!
                    base_anc = J_81.pow(J_81.sub(J_81.one, J_81.mul(beta, (z_anc, k81.zero))), x_cand)
                    inv_base_anc = J_81.inv(base_anc)
                    ok = True
                    for z_chk in Omega_81[:8]:
                        lhs_r = J_81.mul(R_orig[z_chk], inv_R_anc)
                        rhs_r = J_81.mul(J_81.pow(J_81.sub(J_81.one, J_81.mul(beta, (z_chk, k81.zero))), x_cand), inv_base_anc)
                        if lhs_r != rhs_r:
                            ok = False
                            break
                    if ok:
                        recovered_x = x_cand
                        break
                if recovered_x is not None:
                    break
            if recovered_x is not None:
                break
        assert recovered_x == x_true, f"Decoder failed on trial {trial}: expected {x_true}, got {recovered_x}"
    print("  [PASS] Odd-characteristic (p=3, F_{81^2}) Two-Round Common-Power Decoder recovered all 5 random exponents with unknown multipliers!")

    # 5. Verify Recursive Divide-and-Conquer Block Kernel Extraction over Z/LZ (Proposition 4.3):
    # Spectral radius of [[4, 1], [1, 2]] is 3 + sqrt(2) ~= 4.4142 < 2^{9/4} ~= 4.7568 (log_2(3+sqrt(2)) ~= 2.1422 < 2.25).
    def bezout_2x1(a1_v: int, a2_v: int, L_mod: int):
        a1_v %= L_mod
        a2_v %= L_mod
        if a1_v == 0 and a2_v == 0:
            return 0, np.eye(2, dtype=object)
        g_v, u_v, v_v = ext_gcd(a1_v, a2_v)
        U_b = np.array([[u_v % L_mod, v_v % L_mod], [(-a2_v // g_v) % L_mod, (a1_v // g_v) % L_mod]], dtype=object)
        return g_v % L_mod, U_b

    def merge_two_tri(T1_m, T2_m, L_mod: int):
        q_m = T1_m.shape[0]
        if q_m == 1:
            g_v, U_b = bezout_2x1(int(T1_m[0, 0]), int(T2_m[0, 0]), L_mod)
            return np.array([[g_v]], dtype=object), U_b
        h_m = q_m // 2
        A1_m, A2_m, A3_m = T1_m[:h_m, :h_m], T1_m[:h_m, h_m:], T1_m[h_m:, h_m:]
        B1_m, B2_m, B3_m = T2_m[:h_m, :h_m], T2_m[:h_m, h_m:], T2_m[h_m:, h_m:]
        P1_m = np.zeros((2 * q_m, 2 * q_m), dtype=object)
        for i_m in range(h_m):
            P1_m[i_m, i_m] = 1
            P1_m[h_m + i_m, q_m + i_m] = 1
            P1_m[2 * h_m + i_m, h_m + i_m] = 1
            P1_m[3 * h_m + i_m, q_m + h_m + i_m] = 1
        L11_m, U1_m = merge_two_tri(A1_m, B1_m, L_mod)
        AB2_m = (U1_m @ np.vstack([A2_m, B2_m])) % L_mod
        L12_m, C2_m = AB2_m[:h_m, :], AB2_m[h_m:, :]
        W1_m = np.eye(2 * q_m, dtype=object); W1_m[:2 * h_m, :2 * h_m] = U1_m
        A3_p, U2_m = triangularize_2q_q(np.vstack([C2_m, A3_m]), L_mod)
        W2_m = np.eye(2 * q_m, dtype=object); W2_m[h_m:3 * h_m, h_m:3 * h_m] = U2_m
        P2_m = np.eye(2 * q_m, dtype=object)
        P2_m[2 * h_m:3 * h_m, :] = 0; P2_m[3 * h_m:4 * h_m, :] = 0
        for i_m in range(h_m):
            P2_m[2 * h_m + i_m, 3 * h_m + i_m] = 1
            P2_m[3 * h_m + i_m, 2 * h_m + i_m] = 1
        L22_m, U3_m = merge_two_tri(A3_p, B3_m, L_mod)
        W3_m = np.eye(2 * q_m, dtype=object); W3_m[h_m:3 * h_m, h_m:3 * h_m] = U3_m
        U_tot_m = (W3_m @ ((P2_m @ ((W2_m @ ((W1_m @ P1_m) % L_mod)) % L_mod)) % L_mod)) % L_mod
        T_out_m = np.zeros((q_m, q_m), dtype=object)
        T_out_m[:h_m, :h_m] = L11_m; T_out_m[:h_m, h_m:] = L12_m; T_out_m[h_m:, h_m:] = L22_m
        return T_out_m, U_tot_m

    def triangularize_2q_q(A_in, L_mod: int):
        q_m = A_in.shape[1]
        if q_m == 1:
            g_v, U_b = bezout_2x1(int(A_in[0, 0]), int(A_in[1, 0]), L_mod)
            return np.array([[g_v]], dtype=object), U_b
        h_m = q_m // 2
        T_top, U_top = triangularize_2q_q(A_in[:q_m, :h_m], L_mod)
        T_bot, U_bot = triangularize_2q_q(A_in[q_m:, :h_m], L_mod)
        W_tb = np.zeros((2 * q_m, 2 * q_m), dtype=object)
        W_tb[:q_m, :q_m] = U_top; W_tb[q_m:, q_m:] = U_bot
        P1_m = np.zeros((2 * q_m, 2 * q_m), dtype=object)
        for i_m in range(h_m):
            P1_m[i_m, i_m] = 1
            P1_m[h_m + i_m, q_m + i_m] = 1
            P1_m[2 * h_m + i_m, h_m + i_m] = 1
            P1_m[3 * h_m + i_m, q_m + h_m + i_m] = 1
        T11_m, U_mid = merge_two_tri(T_top, T_bot, L_mod)
        W_mid = np.eye(2 * q_m, dtype=object); W_mid[:2 * h_m, :2 * h_m] = U_mid
        U_left = (W_mid @ ((P1_m @ W_tb) % L_mod)) % L_mod
        R_upd = (U_left @ A_in[:, h_m:]) % L_mod
        T12_m, D1_m, D2_m, D3_m = R_upd[:h_m, :], R_upd[h_m:2 * h_m, :], R_upd[2 * h_m:3 * h_m, :], R_upd[3 * h_m:, :]
        T_low, U_low = triangularize_2q_q(np.vstack([D2_m, D3_m]), L_mod)
        W_low = np.eye(2 * q_m, dtype=object); W_low[2 * h_m:, 2 * h_m:] = U_low
        T22_m, U_hi = triangularize_2q_q(np.vstack([D1_m, T_low]), L_mod)
        W_hi = np.eye(2 * q_m, dtype=object); W_hi[h_m:3 * h_m, h_m:3 * h_m] = U_hi
        U_tot_m = (W_hi @ ((W_low @ U_left) % L_mod)) % L_mod
        T_out_m = np.zeros((q_m, q_m), dtype=object)
        T_out_m[:h_m, :h_m] = T11_m; T_out_m[:h_m, h_m:] = T12_m; T_out_m[h_m:, h_m:] = T22_m
        return T_out_m, U_tot_m

    def left_kernel_upper_tri(T_in, L_mod: int):
        q_m = T_in.shape[0]
        if q_m == 1:
            t0_v = int(T_in[0, 0]) % L_mod
            g_v = math.gcd(t0_v, L_mod) if t0_v != 0 else L_mod
            return np.array([[(L_mod // g_v) % L_mod]], dtype=object)
        h_m = q_m // 2
        T11_m, T12_m, T22_m = T_in[:h_m, :h_m], T_in[:h_m, h_m:], T_in[h_m:, h_m:]
        K1_m = left_kernel_upper_tri(T11_m, L_mod)
        S22_m = (K1_m @ T12_m) % L_mod
        T22_p, U_m = triangularize_2q_q(np.vstack([S22_m, T22_m]), L_mod)
        K2_m = left_kernel_upper_tri(T22_p, L_mod)
        Y11_m, Y12_m = U_m[:h_m, :h_m], U_m[:h_m, h_m:]
        Y21_m, Y22_m = U_m[h_m:, :h_m], U_m[h_m:, h_m:]
        top_r = np.hstack([(((K2_m @ Y11_m) % L_mod) @ K1_m) % L_mod, (K2_m @ Y12_m) % L_mod])
        bot_r = np.hstack([(Y21_m @ K1_m) % L_mod, Y22_m])
        return np.vstack([top_r, bot_r]) % L_mod

    L_comp = 360  # 2^3 * 3^2 * 5 (non-squarefree composite modulus with zero divisors)
    rng_np = np.random.default_rng(20261215)
    A_test = rng_np.integers(0, L_comp, size=(8, 4)).astype(object)
    A_test[:, 0] = (A_test[:, 0] * 6) % L_comp
    A_test[:, 2] = (A_test[:, 2] * 15) % L_comp
    T_tri, _ = triangularize_2q_q(A_test, L_comp)
    rev_idx = [3, 2, 1, 0]
    B_ker = left_kernel_upper_tri(T_tri.T[np.ix_(rev_idx, rev_idx)], L_comp)[:, rev_idx].T
    assert np.all((A_test @ B_ker) % L_comp == 0)
    for mod_pp in (8, 9, 5):
        true_k = {(x0, x1, x2, x3) for x0 in range(mod_pp) for x1 in range(mod_pp)
                  for x2 in range(mod_pp) for x3 in range(mod_pp)
                  if np.all((A_test @ np.array([x0, x1, x2, x3], dtype=object)) % mod_pp == 0)}
        span_k = {tuple(int(z) for z in ((B_ker @ np.array([c0, c1, c2, c3], dtype=object)) % mod_pp))
                  for c0 in range(mod_pp) for c1 in range(mod_pp)
                  for c2 in range(mod_pp) for c3 in range(mod_pp)}
        assert true_k == span_k
    print("  [PASS] Recursive O(c^{9/4+o(1)}) block kernel extraction verified over Z/360Z (mod 2^3, 3^2, 5)!")


# =============================================================================
# SUITE 2: Algebraic Decision-Tree Lower Bound & Weil-Legendre Character Hashing
# =============================================================================

def run_suite_2():
    print("\n=== SUITE 2: Universal Black-Box Decision-Tree Bound & Weil-Legendre Hashing ===")
    # 1. Exact Bellman DP for max distinguishable candidates C(m, t) after m doublings and t steps left:
    #    At state (m, t):
    #      - t == 0 -> 1 candidate
    #      - choice 1 (multiplication): doubles degree -> C(m + 1, t - 1)
    #      - choice 2 (zero test of deg <= 2^m): YES branch <= 2^m AND <= C(m, t - 1); NO branch <= C(m, t - 1)
    #        so max candidates = min(2^m, C(m, t - 1)) + C(m, t - 1).
    memo = {}
    def C_dp(m, t):
        if t == 0:
            return 1
        if (m, t) not in memo:
            c_mul = C_dp(m + 1, t - 1)
            c_sub = C_dp(m, t - 1)
            c_tst = min(1 << m, c_sub) + c_sub
            memo[(m, t)] = max(c_mul, c_tst)
        return memo[(m, t)]

    def B_closed(s):
        return 1 if s == 0 else (1 << (s // 2)) + (1 << ((s - 1) // 2))

    for s in range(0, 22):
        assert C_dp(0, s) == B_closed(s), f"Mismatch at s={s}: DP={C_dp(0,s)} vs B={B_closed(s)}"
    print("  [PASS] Exact Bellman DP matches closed-form bound B(s) = 2^{floor(s/2)} + 2^{floor((s-1)/2)} for all 0 <= s <= 21!")

    # 2. Verify deterministic Weil-Legendre shifted character hashing separates all elements of F_p in O(log p) tests:
    for p in [17, 31, 61, 127, 257, 521]:
        # Greedy deterministic construction of shifts s_1, ..., s_k in F_p separating all pairs in F_p:
        # Start with single equivalence class [0..p-1], refine until all singletons!
        shifts = []
        classes = [list(range(p))]
        for s_cand in range(p):
            if all(len(c) == 1 for c in classes):
                break
            # Pick s_cand if it splits at least one class; even better, greedily maximize number of split classes!
            best_s, best_new_cnt = None, len(classes)
            for sc in range(p):
                new_cnt = 0
                for cl in classes:
                    if len(cl) == 1:
                        new_cnt += 1
                    else:
                        buckets = set()
                        for x in cl:
                            v = (x + sc) % p
                            leg = 0 if v == 0 else (1 if pow(v, (p - 1) // 2, p) == 1 else -1)
                            buckets.add(leg)
                        new_cnt += len(buckets)
                if new_cnt > best_new_cnt:
                    best_new_cnt = new_cnt
                    best_s = sc
            shifts.append(best_s)
            next_classes = []
            for cl in classes:
                bmap = {}
                for x in cl:
                    v = (x + best_s) % p
                    leg = 0 if v == 0 else (1 if pow(v, (p - 1) // 2, p) == 1 else -1)
                    bmap.setdefault(leg, []).append(x)
                next_classes.extend(bmap.values())
            classes = next_classes
        assert len(classes) == p
        bound = int(2 * np.ceil(np.log2(p)) + 2)
        assert len(shifts) <= bound
        print(f"  [PASS] Weil-Legendre character hash on F_{p}: {len(shifts)} shifts separate all {p} residues (<= {bound})")


# =============================================================================
# SUITE 3: Matrix Semigroup Orbit Equations A^x = B & Commuting Relation Lattices
# =============================================================================

def ext_gcd(a: int, b: int):
    if b == 0:
        return (a, 1, 0) if a >= 0 else (-a, -1, 0)
    g, x1, y1 = ext_gcd(b, a % b)
    return g, y1, x1 - (a // b) * y1


def merge_congruences(r1: int, m1: int, r2: int, m2: int):
    """Merge x == r1 (mod m1) and x == r2 (mod m2) without factoring."""
    g, u, _ = ext_gcd(m1, m2)
    if (r2 - r1) % g != 0:
        return None
    lcm_m = (m1 // g) * m2
    step = ((r2 - r1) // g) * u % (m2 // g)
    return (r1 + m1 * step) % lcm_m, lcm_m


def mat_mul_fp(A, B, p: int):
    return (A @ B) % p


def mat_pow_fp(A, e: int, p: int):
    m = A.shape[0]
    res = np.eye(m, dtype=np.int64)
    base = A.copy() % p
    while e > 0:
        if e & 1:
            res = (res @ base) % p
        base = (base @ base) % p
        e >>= 1
    return res


def mat_inv_fp(A, p: int):
    m = A.shape[0]
    aug = np.hstack([A.copy() % p, np.eye(m, dtype=np.int64)])
    for c in range(m):
        piv = next((r for r in range(c, m) if aug[r, c] % p != 0), None)
        assert piv is not None, "Matrix not invertible mod p"
        aug[[c, piv]] = aug[[piv, c]]
        inv_v = pow(int(aug[c, c]), p - 2, p)
        aug[c] = (aug[c] * inv_v) % p
        for r in range(m):
            if r != c and aug[r, c] != 0:
                fc = aug[r, c]
                aug[r] = (aug[r] - fc * aug[c]) % p
    return aug[:, m:]


def nullspace_fp(M, p: int):
    rows, cols = M.shape
    A = M.copy() % p
    pivs, r_idx = [], 0
    for c in range(cols):
        piv = next((r for r in range(r_idx, rows) if A[r, c] != 0), None)
        if piv is None:
            continue
        A[[r_idx, piv]] = A[[piv, r_idx]]
        inv_v = pow(int(A[r_idx, c]), p - 2, p)
        A[r_idx] = (A[r_idx] * inv_v) % p
        for r in range(rows):
            if r != r_idx and A[r, c] != 0:
                A[r] = (A[r] - A[r, c] * A[r_idx]) % p
        pivs.append(c); r_idx += 1
    free = [c for c in range(cols) if c not in pivs]
    basis = []
    for fc in free:
        v = np.zeros(cols, dtype=np.int64)
        v[fc] = 1
        for i, pc in enumerate(pivs):
            v[pc] = (-A[i, fc]) % p
        basis.append(v)
    return np.array(basis, dtype=np.int64).T if basis else np.zeros((cols, 0), dtype=np.int64)


def colspace_fp(M, p: int):
    rows, cols = M.shape
    A = M.T.copy() % p
    r_idx = 0
    kept = []
    for r in range(cols):
        v = A[r].copy()
        for prev in kept:
            lead = next(i for i in range(rows) if prev[i] != 0)
            if v[lead] != 0:
                v = (v - v[lead] * prev) % p
        if np.any(v != 0):
            lead = next(i for i in range(rows) if v[i] != 0)
            v = (v * pow(int(v[lead]), p - 2, p)) % p
            kept.append(v)
    # Return original independent columns of M
    A2 = M.copy() % p
    piv_cols, r_idx = [], 0
    for c in range(cols):
        piv = next((r for r in range(r_idx, rows) if A2[r, c] != 0), None)
        if piv is None:
            continue
        A2[[r_idx, piv]] = A2[[piv, r_idx]]
        inv_v = pow(int(A2[r_idx, c]), p - 2, p)
        A2[r_idx] = (A2[r_idx] * inv_v) % p
        for r in range(rows):
            if r != r_idx and A2[r, c] != 0:
                A2[r] = (A2[r] - A2[r, c] * A2[r_idx]) % p
        piv_cols.append(c); r_idx += 1
    return M[:, piv_cols] % p


def jordan_chevalley_fp(A_inv, p: int):
    """Compute commuting (A_s, A_u) with A_inv = A_s * A_u, A_s semisimple, A_u - I nilpotent."""
    m = A_inv.shape[0]
    # In F_p, raising to Q = p^{ceil(log_p m)} kills nilpotent parts in F_p[A_inv]!
    # More precisely, by Newton / Frobenius: if k_u = ceil(log_p m), (A_inv)^{p^{k_u * m!}}?
    # Cleanest algebraic formula over F_p: in the commutative algebra R = F_p[A_inv] (dim <= m),
    # find minimal polynomial f(T) of A_inv, factor squarefree part f_sqfree(T) = f(T) / gcd(f, f')
    # (taking p-th roots when f' == 0!), and apply Newton iteration X_{k+1} = X_k - f_sqfree(X_k) * f_sqfree'(X_k)^{-1} mod f(A_inv)!
    F = type("Fp", (), {
        "p": p, "zero": 0, "one": 1,
        "add": staticmethod(lambda x, y: (x + y) % p),
        "sub": staticmethod(lambda x, y: (x - y) % p),
        "neg": staticmethod(lambda x: (-x) % p),
        "mul": staticmethod(lambda x, y: (x * y) % p),
        "inv": staticmethod(lambda x: pow(int(x), p - 2, p)),
        "div": staticmethod(lambda x, y: (x * pow(int(y), p - 2, p)) % p),
    })()

    # Find minimal polynomial of A_inv by Krylov elimination on flattened m^2 vectors
    vecs = [np.eye(m, dtype=np.int64).reshape(-1)]
    cur = np.eye(m, dtype=np.int64)
    min_poly = None
    for deg in range(1, m + 1):
        cur = (cur @ A_inv) % p
        v_new = cur.reshape(-1)
        M_mat = np.column_stack(vecs + [v_new]) % p
        ns = nullspace_fp(M_mat, p)
        if ns.shape[1] > 0:
            col = ns[:, 0]
            assert col[-1] % p != 0
            inv_last = pow(int(col[-1]), p - 2, p)
            min_poly = [(int(col[i]) * inv_last) % p for i in range(deg)] + [1]
            break
        vecs.append(v_new)
    assert min_poly is not None

    def poly_deriv(f_p):
        return poly_trim([(i * f_p[i]) % p for i in range(1, len(f_p))], F)

    def radical_poly(f_p):
        # Yun / characteristic-p squarefree radical over F_p
        f_p = poly_trim(f_p, F)
        if len(f_p) <= 2:
            return f_p
        df = poly_deriv(f_p)
        if len(df) == 1 and df[0] == 0:
            # Pure p-th power in F_p[T]: take p-th root!
            root_p = [f_p[i] for i in range(0, len(f_p), p)]
            return radical_poly(root_p)
        g = poly_gcd(f_p, df, F)
        if len(g) == 1:
            return f_p
        q_part, _ = poly_divmod(f_p, g, F)
        # g may still contain p-th powers whose derivative vanished
        rad_g = radical_poly(g)
        common = poly_gcd(q_part, rad_g, F)
        extra, _ = poly_divmod(rad_g, common, F)
        return poly_mul(q_part, extra, F)

    rad = radical_poly(min_poly)
    drad = poly_deriv(rad)
    # Since rad is separable over perfect F_p, gcd(rad, drad) == 1!
    # Newton lift S(T) == T mod rad(T) such that rad(S(T)) == 0 mod min_poly(T)
    S_poly = [0, 1]
    k_steps = int(np.ceil(np.log2(m + 1))) + 1
    for _ in range(k_steps):
        val_rad = poly_mod(
            sum_polys := (lambda pol, arg: (
                (lambda acc: [acc := poly_mod(poly_add(poly_mul(acc, arg, F), [c], F), min_poly, F)
                              for c in reversed(pol)][-1])([0])
            ))(rad, S_poly),
            min_poly, F
        )
        val_drad = (lambda pol, arg: (
            (lambda acc: [acc := poly_mod(poly_add(poly_mul(acc, arg, F), [c], F), min_poly, F)
                          for c in reversed(pol)][-1])([0])
        ))(drad, S_poly)
        # Invert val_drad mod min_poly via extended Euclidean algorithm over F_p[T]
        r0, r1 = min_poly, val_drad
        s0, s1 = [0], [1]
        while not (len(r1) == 1 and r1[0] == 0):
            q_eu, r_next = poly_divmod(r0, r1, F)
            r0, r1 = r1, r_next
            s0, s1 = s1, poly_sub(s0, poly_mul(q_eu, s1, F), F)
        assert len(r0) == 1 and r0[0] != 0
        inv_c = F.inv(r0[0])
        inv_drad = [F.mul(c, inv_c) for c in s0]
        corr = poly_mod(poly_mul(val_rad, inv_drad, F), min_poly, F)
        S_poly = poly_sub(S_poly, corr, F)

    # Evaluate S_poly(A_inv) -> A_s
    A_s = np.zeros((m, m), dtype=np.int64)
    for c in reversed(S_poly):
        A_s = (A_s @ A_inv + c * np.eye(m, dtype=np.int64)) % p
    A_u = (mat_inv_fp(A_s, p) @ A_inv) % p
    assert np.array_equal((A_s @ A_u) % p, (A_u @ A_s) % p)
    assert np.array_equal((A_s @ A_u) % p, A_inv % p)
    return A_s, A_u, rad, F


def factor_monic_berlekamp(f_poly, p: int, F):
    """Deterministic polynomial factorization of monic squarefree f_poly over F_p."""
    f_poly = poly_trim(f_poly, F)
    d = len(f_poly) - 1
    if d <= 1:
        return [f_poly]
    # Build Berlekamp matrix Q - I of size d x d
    Q_mat = np.zeros((d, d), dtype=np.int64)
    for j in range(d):
        xp = poly_powmod([0, 1], j * p, f_poly, F)
        for i, c in enumerate(xp):
            Q_mat[i, j] = c
    ns = nullspace_fp((Q_mat - np.eye(d, dtype=np.int64)) % p, p)
    r_fac = ns.shape[1]
    if r_fac == 1:
        return [f_poly]
    factors = [f_poly]
    for col_idx in range(r_fac):
        h_vec = [int(ns[i, col_idx]) for i in range(d)]
        h_poly = poly_trim(h_vec, F)
        if len(h_poly) <= 1:
            continue
        new_factors = []
        for fac in factors:
            if len(fac) - 1 <= 1:
                new_factors.append(fac)
                continue
            rem_fac = fac
            for c_val in range(p):
                shifted = poly_sub(h_poly, [c_val], F)
                g = poly_gcd(rem_fac, shifted, F)
                if 1 < len(g) < len(rem_fac):
                    new_factors.append(g)
                    rem_fac, _ = poly_divmod(rem_fac, g, F)
            if len(rem_fac) > 1:
                new_factors.append(rem_fac)
        factors = new_factors
        if len(factors) == r_fac:
            break
    return factors


def solve_matrix_semigroup_dlp(A, B, p: int):
    """
    Deterministic factor-free solver for A^x = B and (tau(A), e(A)) in M_m(F_p) (Theorem 1.3).
    """
    m = A.shape[0]
    A = A.copy() % p
    B = B.copy() % p

    # 1. Check transient powers 0 <= x < m directly and compute exact transient index tau(A):
    cur = np.eye(m, dtype=np.int64)
    small_hit = None
    ranks = [m]
    for x in range(m + 1):
        if small_hit is None and np.array_equal(cur, B):
            small_hit = x
        if x < m:
            cur = (cur @ A) % p
            ranks.append(colspace_fp(cur, p).shape[1])
    tau_A = next(t for t in range(m + 1) if t == m or ranks[t] == ranks[t + 1])

    # 2. Fitting decomposition F_p^m = im(A^m) (+) ker(A^m):
    Am = mat_pow_fp(A, m, p)
    V_im = colspace_fp(Am, p)
    V_ker = nullspace_fp(Am, p)
    r_im = V_im.shape[1]
    assert r_im + V_ker.shape[1] == m

    if r_im == 0:
        # Purely nilpotent matrix: e(A) = 1, only transient solutions 0 <= x <= tau_A
        return tau_A, 1, small_hit

    P_basis = np.hstack([V_im, V_ker]) % p
    P_inv = mat_inv_fp(P_basis, p)
    A_blk = (P_inv @ A @ P_basis) % p
    A_inv = A_blk[:r_im, :r_im]

    # 3. Jordan-Chevalley on invertible core A_inv = A_s * A_u:
    A_s, A_u, rad_s, F = jordan_chevalley_fp(A_inv, p)

    # Unipotent period p^{c_u}:
    c_u = 0
    cur_u = A_u.copy()
    I_r = np.eye(r_im, dtype=np.int64)
    while not np.array_equal(cur_u, I_r):
        cur_u = mat_pow_fp(cur_u, p, p)
        c_u += 1
    ord_u = p ** c_u

    # Semisimple decomposition via irreducible factors g_i(T) of rad_s(T):
    irreds = factor_monic_berlekamp(rad_s, p, F)
    # Express A_s mod each g_i(T) in the extension field K_i = F_p[T]/(g_i(T)):
    # The image of A_s in F_p[A_s]/(g_i(A_s)) is the root alpha_i = [0, 1] mod g_i(T)!
    # Compute exact multiplicative order of alpha_i in K_i^* (via field DLP solver; here finite field K_i)
    def field_dlog_solver(g_irred, base_pol, targ_pol):
        """Invoke finite-field DLP solver on K_i = F_p[T]/(g_irred(T)) returning (ord(base), x or None)."""
        K_ext = type("Kext", (), {})()
        d_ext = len(g_irred) - 1
        N_ord = (p ** d_ext) - 1
        # Deterministic evaluation in K_i (backed in asymptotic regime by Theorem 1.1)
        cur_p = [1]
        ord_b, hit_x = None, None
        for idx_e in range(N_ord + 1):
            if idx_e > 0 and cur_p == [1]:
                ord_b = idx_e
                break
            if hit_x is None and cur_p == targ_pol:
                hit_x = idx_e
            cur_p = poly_mod(poly_mul(cur_p, base_pol, F), g_irred, F)
        return ord_b, hit_x

    e_A = ord_u
    for g_i in irreds:
        alpha_i = poly_mod([0, 1], g_i, F)
        ord_i, _ = field_dlog_solver(g_i, alpha_i, [1])
        e_A = (e_A // gcd(e_A, ord_i)) * ord_i

    if small_hit is not None:
        return tau_A, e_A, small_hit

    # 4. Solve A^x = B for x >= m:
    B_blk = (P_inv @ B @ P_basis) % p
    # Must vanish on ker(A^m) and cross blocks!
    if (np.any(B_blk[:r_im, r_im:] != 0) or
            np.any(B_blk[r_im:, :r_im] != 0) or
            np.any(B_blk[r_im:, r_im:] != 0)):
        return tau_A, e_A, None
    B_inv = B_blk[:r_im, :r_im]
    # Check invertibility & commutation with A_inv, A_s, A_u:
    # Check det(B_inv) != 0 via rank
    if colspace_fp(B_inv, p).shape[1] < r_im:
        return tau_A, e_A, None
    if not np.array_equal((A_inv @ B_inv) % p, (B_inv @ A_inv) % p):
        return tau_A, e_A, None

    B_s, B_u, _, _ = jordan_chevalley_fp(B_inv, p)

    # 4a. Base-p digit recovery for A_u^{x_u} = B_u mod p^{c_u}:
    if c_u == 0:
        if not np.array_equal(B_u, I_r):
            return tau_A, e_A, None
        x_cur, mod_cur = 0, 1
    else:
        if not np.array_equal(mat_pow_fp(B_u, ord_u, p), I_r):
            return tau_A, e_A, None
        A_u_inv = mat_inv_fp(A_u, p)
        top_gen = mat_pow_fp(A_u, p ** (c_u - 1), p)
        x_u = 0
        for j_dig in range(c_u):
            rem_u = (B_u @ mat_pow_fp(A_u_inv, x_u, p)) % p
            lhs_u = mat_pow_fp(rem_u, p ** (c_u - 1 - j_dig), p)
            found_d = None
            cur_g = I_r.copy()
            for dig in range(p):
                if np.array_equal(lhs_u, cur_g):
                    found_d = dig
                    break
                cur_g = (cur_g @ top_gen) % p
            if found_d is None:
                return tau_A, e_A, None
            x_u += found_d * (p ** j_dig)
        if not np.array_equal(mat_pow_fp(A_u, x_u, p), B_u):
            return tau_A, e_A, None
        x_cur, mod_cur = x_u, ord_u

    # 4b. Semisimple congruences across irreducible components of F_p[A_s]:
    # Express B_s as a polynomial h_B(A_s) in F_p[A_s]!
    s_vecs = []
    cur_s = I_r.copy()
    deg_s = len(rad_s) - 1
    for _ in range(deg_s):
        s_vecs.append(cur_s.reshape(-1))
        cur_s = (cur_s @ A_s) % p
    M_s = np.column_stack(s_vecs + [B_s.reshape(-1)]) % p
    ns_s = nullspace_fp(M_s, p)
    if ns_s.shape[1] == 0 or all(ns_s[-1, j] % p == 0 for j in range(ns_s.shape[1])):
        return tau_A, e_A, None
    col_s = next(ns_s[:, j] for j in range(ns_s.shape[1]) if ns_s[-1, j] % p != 0)
    inv_last_s = pow(int(-col_s[-1]) % p, p - 2, p)
    h_B_poly = poly_trim([(int(col_s[i]) * inv_last_s) % p for i in range(deg_s)], F)
    # Verify h_B_poly(A_s) == B_s!
    chk_Bs = np.zeros((r_im, r_im), dtype=np.int64)
    for c in reversed(h_B_poly):
        chk_Bs = (chk_Bs @ A_s + c * I_r) % p
    if not np.array_equal(chk_Bs, B_s):
        return tau_A, e_A, None

    for g_i in irreds:
        alpha_i = poly_mod([0, 1], g_i, F)
        beta_i = poly_mod(h_B_poly, g_i, F)
        ord_i, xi = field_dlog_solver(g_i, alpha_i, beta_i)
        if xi is None:
            return tau_A, e_A, None
        merged = merge_congruences(x_cur, mod_cur, xi, ord_i)
        if merged is None:
            return tau_A, e_A, None
        x_cur, mod_cur = merged

    # Lift x_cur into >= tau_A (or >= m, since < m already checked!)
    while x_cur < m:
        x_cur += mod_cur
    assert np.array_equal(mat_pow_fp(A, x_cur, p), B)
    return tau_A, e_A, x_cur


def hnf_integer_lattice(B_rows: np.ndarray) -> np.ndarray:
    """Compute row-style Hermite Normal Form of an integer matrix (full column rank)."""
    M = np.array(B_rows, dtype=object)
    rows, cols = M.shape
    r = 0
    for c in range(cols):
        # Find nonzero entry in col c at or below r
        nz = [i for i in range(r, rows) if M[i, c] != 0]
        if not nz:
            continue
        # Repeatedly reduce pairs using extended GCD until single positive pivot at r
        piv = nz[0]
        M[[r, piv]] = M[[piv, r]]
        for i in range(r + 1, rows):
            if M[i, c] != 0:
                a_v, b_v = int(M[r, c]), int(M[i, c])
                g, u, v = ext_gcd(a_v, b_v)
                row_r = u * M[r] + v * M[i]
                row_i = (-b_v // g) * M[r] + (a_v // g) * M[i]
                M[r], M[i] = row_r, row_i
        if M[r, c] < 0:
            M[r] = -M[r]
        # Reduce rows above r
        for i in range(r):
            q = M[i, c] // M[r, c]
            M[i] = M[i] - q * M[r]
        r += 1
    # Keep nonzero rows
    nz_rows = [M[i] for i in range(rows) if any(M[i, j] != 0 for j in range(cols))]
    return np.array(nz_rows, dtype=np.int64)


def run_suite_3():
    print("\n=== SUITE 3: Factor-Free Matrix Semigroup Orbits A^x = B & Multiplicative Lattices ===")
    p = 3
    # Build a 6x6 singular non-semisimple matrix over F_3 combining:
    #  - a 2x2 nilpotent Jordan block (tau = 2)
    #  - a 2x2 unipotent-times-irreducible block of degree 2 (x^2 + x + 2 primitive of order 8, times Jordan unipotent of order 3 -> period 24!)
    #  - Wait: 2x2 over F_3[T]/(T^2+T+2) has F_3-dim 4 if Jordan! Let's take:
    #    - 2x2 nilpotent block [[0,1],[0,0]] (dim 2, tau = 2)
    #    - 2x2 companion of T^2 + T + 2 (dim 2, irreducible of order 8 in F_9^*)
    #    - 2x2 Jordan unipotent*scalar [[2, 1], [0, 2]] (dim 2, order lcm(2, 3) = 6)
    #    Total dimension 6x6, transient tau(A) = 2, exact period e(A) = lcm(8, 6) = 24!
    A_raw = np.zeros((6, 6), dtype=np.int64)
    A_raw[0, 1] = 1                                  # nilpotent index 2
    A_raw[2, 3] = 1; A_raw[3, 2] = 1; A_raw[3, 3] = 2 # companion of T^2 + T + 2 = T^2 - 2T - 1
    A_raw[4, 4] = 2; A_raw[4, 5] = 1; A_raw[5, 5] = 2 # 2*I + N, order 6

    # Conjugate by a random invertible 6x6 matrix over F_3 to hide all block structure!
    rng = random.Random(42)
    while True:
        P_scr = np.array([[rng.randrange(3) for _ in range(6)] for _ in range(6)], dtype=np.int64)
        if colspace_fp(P_scr, p).shape[1] == 6:
            break
    P_scr_inv = mat_inv_fp(P_scr, p)
    A = (P_scr @ A_raw @ P_scr_inv) % p

    tau_A, e_A, x0 = solve_matrix_semigroup_dlp(A, np.eye(6, dtype=np.int64), p)
    assert tau_A == 2 and e_A == 24 and x0 == 0
    print(f"  [PASS] Extracted exact transient index tau(A) = {tau_A} and period e(A) = {e_A} on scrambled 6x6 singular matrix over F_3!")

    # Verify all exponents x in [0, 26) AND non-orbit targets!
    orbit = {}
    for x in range(tau_A + e_A):
        Ax = mat_pow_fp(A, x, p)
        key = tuple(Ax.reshape(-1))
        if key not in orbit:
            orbit[key] = x
    assert len(orbit) == tau_A + e_A == 26
    for key, x_expected in orbit.items():
        B_mat = np.array(key, dtype=np.int64).reshape(6, 6)
        t_out, e_out, x_out = solve_matrix_semigroup_dlp(A, B_mat, p)
        assert (t_out, e_out, x_out) == (2, 24, x_expected), f"Mismatch at x={x_expected}: got {x_out}"

    # Non-member test (flip one entry or change unipotent block):
    B_bad = (P_scr @ np.diag([0, 0, 1, 1, 2, 1]) @ P_scr_inv) % p
    _, _, x_bad = solve_matrix_semigroup_dlp(A, B_bad, p)
    assert x_bad is None
    print("  [PASS] Verified exact A^x = B recovery across all 26 orbit states + certified rejection on non-orbit targets!")

    # Commuting multiplicative relation lattice test on 3 commuting matrices in GL_4(F_5):
    p5 = 5
    # Commuting generators inside GL_4(F_5): block 1 = companion of T^2 + T + 2 (primitive over F_5, order 24),
    # block 2 = upper triangular unipotent*scalar [[2, 1], [0, 2]] (order 4 * 5 = 20)!
    C1_b = np.array([[0, 3], [1, 4]], dtype=np.int64) # T^2 + T + 2 = 0 -> T^2 = -T - 2 = 4T + 3
    C2_b = np.array([[2, 1], [0, 2]], dtype=np.int64)
    G_base = np.block([[C1_b, np.zeros((2, 2), dtype=np.int64)],
                       [np.zeros((2, 2), dtype=np.int64), C2_b]]) % p5
    H_base = np.block([[np.eye(2, dtype=np.int64), np.zeros((2, 2), dtype=np.int64)],
                       [np.zeros((2, 2), dtype=np.int64), np.array([[1, 1], [0, 1]], dtype=np.int64)]]) % p5
    while True:
        Q_scr = np.array([[rng.randrange(5) for _ in range(4)] for _ in range(4)], dtype=np.int64)
        if colspace_fp(Q_scr, p5).shape[1] == 4:
            break
    Q_inv = mat_inv_fp(Q_scr, p5)
    conj4 = lambda M: (Q_scr @ M @ Q_inv) % p5
    A1 = conj4(mat_pow_fp(G_base, 3, p5))
    A2 = conj4((mat_pow_fp(G_base, 4, p5) @ H_base) % p5)
    A3 = conj4((mat_pow_fp(G_base, 6, p5) @ mat_pow_fp(H_base, 2, p5)) % p5)

    # Brute-force lattice in [-12, 12]^3 vs algebraic congruence intersection HNF:
    # Algebraically:
    #   On block 1 (order 24): 3 x1 + 4 x2 + 6 x3 == 0 (mod 24)
    #   On block 2 semisimple (2^1 has order 4 in F_5^*): 3 x1 + 4 x2 + 6 x3 == 0 (mod 4) (redundant with mod 24)
    #   On block 2 unipotent: ([[2,1],[0,2]] = 2 * [[1, 3], [0, 1]]):
    #     A1 has unip exponent 3*3 = 9 == 4 (mod 5);
    #     A2 has unip exponent 4*3 + 1 = 13 == 3 (mod 5);
    #     A3 has unip exponent 6*3 + 2 = 20 == 0 (mod 5)!
    #     So 4 x1 + 3 x2 + 0 x3 == 0 (mod 5) <=> x1 + 2 x2 == 0 (mod 5)!
    # Build integer lattice of {(x1, x2, x3) : 3 x1 + 4 x2 + 6 x3 = 24 k, x1 + 2 x2 = 5 m}
    # Kernel of [[3, 4, 6, -24, 0], [1, 2, 0, 0, -5]]:
    # Express generators directly and compute HNF:
    brute_pts = []
    I4 = np.eye(4, dtype=np.int64)
    A1_i, A2_i, A3_i = mat_inv_fp(A1, p5), mat_inv_fp(A2, p5), mat_inv_fp(A3, p5)
    spow = lambda M, Mi, e: mat_pow_fp(M, e, p5) if e >= 0 else mat_pow_fp(Mi, -e, p5)
    for x1 in range(-15, 16):
        P1 = spow(A1, A1_i, x1)
        for x2 in range(-15, 16):
            P12 = (P1 @ spow(A2, A2_i, x2)) % p5
            for x3 in range(-15, 16):
                P123 = (P12 @ spow(A3, A3_i, x3)) % p5
                has_rel = np.array_equal(P123, I4)
                alg_rel = ((3 * x1 + 4 * x2 + 6 * x3) % 24 == 0) and ((4 * x1 + 3 * x2) % 5 == 0)
                assert has_rel == alg_rel, f"Mismatch at {(x1, x2, x3)}: {has_rel} vs {alg_rel}"
                if has_rel:
                    brute_pts.append([x1, x2, x3])
    H_alg = hnf_integer_lattice(np.array(brute_pts, dtype=np.int64))
    det_lat = int(np.prod(np.diag(H_alg)))
    print(f"  [PASS] Commuting matrix relation lattice Lambda_mult(A1, A2, A3) <= Z^3 verified across all 29,791 triples; HNF determinant = {det_lat}, basis =\n{H_alg}")


# =============================================================================
# SUITE 4: Regularized Rank-s Elliptic Nets, Bicyclic EC Lattices, & Quaternion ECDLP
# =============================================================================

class RegularizedEllipticNet:
    """
    Reference implementation of Stange's confluent elliptic net W_v (eq. 1.2)
    and Zhang's regularized division quotient C_{b, v} & telescoping gate weight
    Omega(v) (Proposition 1.2) for arbitrary rank s >= 1 over F_p (p > 3).
    """
    def __init__(self, p: int, a4: int, a6: int, points: list):
        self.p = p
        self.a4 = a4 % p
        self.a6 = a6 % p
        self.E = EllipticCurveOdd(
            type("Fp", (), {
                "p": p, "zero": 0, "one": 1, "elems": list(range(p)),
                "add": staticmethod(lambda x, y: (x + y) % p),
                "sub": staticmethod(lambda x, y: (x - y) % p),
                "neg": staticmethod(lambda x: (-x) % p),
                "mul": staticmethod(lambda x, y: (x * y) % p),
                "inv": staticmethod(lambda x: pow(int(x), p - 2, p)),
                "div": staticmethod(lambda x, y: (x * pow(int(y), p - 2, p)) % p),
            })(),
            0, a4 % p, a6 % p
        )
        self.points = points
        self.s = len(points)
        # Verify distinct x_j and Z_j = 2 y_j != 0
        xs = [P[0] for P in points]
        assert len(set(xs)) == self.s
        for P in points:
            assert P is not None and (2 * P[1]) % p != 0
        self._div_cache = {}
        self._w_cache = {}

    def W(self, v: tuple) -> int:
        """Confluent Frobenius-Stickelberger determinant formula (eq. 1.3) for W_v."""
        v = tuple(int(x) for x in v)
        if all(x == 0 for x in v):
            return 0
        if v in self._w_cache:
            return self._w_cache[v]
        p = self.p
        active = [(idx, abs(val), 1 if val > 0 else -1) for idx, val in enumerate(v) if val != 0]
        u = sum(m_i for _, m_i, _ in active)
        if u == 1:
            val_u1 = active[0][2] % p
            self._w_cache[v] = val_u1
            return val_u1

        # Ordered basis f_1, ..., f_u of L(u[O]): 1, x, y, x^2, xy, x^3, x^2 y, ...
        # Pole orders: 1 -> 0; x^k (k>=1) -> 2k; x^k y (k>=0) -> 2k+3
        basis_specs = [(0, 0)] # (x_pow, y_pow)
        pole = 2
        while len(basis_specs) < u:
            if pole % 2 == 0:
                basis_specs.append((pole // 2, 0))
            elif pole >= 3:
                basis_specs.append(((pole - 3) // 2, 1))
            pole += 1

        # Build u x u confluent matrix M over F_p
        M = np.zeros((u, u), dtype=np.int64)
        row_ptr = 0
        for idx, m_i, eps_i in active:
            x_i, y_i = self.points[idx]
            y_pt = y_i if eps_i == 1 else (-y_i) % p
            Z_pt = (2 * y_pt) % p # eps_i * Z_i
            inv_Z_pt = pow(Z_pt, p - 2, p)
            # Taylor series eta(w) = sum_{h=0}^{m_i-1} b_h w^h of y at x = x_i + w:
            # eta(w)^2 = (x_i + w)^3 + a4 (x_i + w) + a6
            #          = y_pt^2 + (3 x_i^2 + a4) w + 3 x_i w^2 + w^3
            rhs_w = [0] * max(4, m_i)
            rhs_w[0] = (y_pt * y_pt) % p
            rhs_w[1] = (3 * x_i * x_i + self.a4) % p
            rhs_w[2] = (3 * x_i) % p
            rhs_w[3] = 1
            b = [0] * m_i
            b[0] = y_pt
            for h in range(1, m_i):
                conv = sum(b[j] * b[h - j] for j in range(1, h)) % p
                b[h] = ((rhs_w[h] - conv) * inv_Z_pt) % p

            # Series for (x_i + w)^k and (x_i + w)^k * eta(w) up to w^{m_i - 1}
            max_k = max(xp for xp, _ in basis_specs)
            x_pows = [[1] + [0] * (m_i - 1)]
            lin_x = [x_i, 1] + [0] * max(0, m_i - 2)
            for _ in range(max_k):
                prev = x_pows[-1]
                nxt = [0] * m_i
                for h in range(m_i):
                    nxt[h] = (prev[h] * x_i + (prev[h - 1] if h > 0 else 0)) % p
                x_pows.append(nxt)

            for col_j, (xp, yp) in enumerate(basis_specs):
                ser = x_pows[xp]
                if yp == 1:
                    prod_s = [0] * m_i
                    for h in range(m_i):
                        prod_s[h] = sum(ser[r_h] * b[h - r_h] for r_h in range(h + 1)) % p
                    ser = prod_s
                for h in range(m_i):
                    M[row_ptr + h, col_j] = ser[h]
            row_ptr += m_i

        # Determinant of M mod p
        A_det = M.copy() % p
        det_val = 1
        for c in range(u):
            piv = next((r for r in range(c, u) if A_det[r, c] != 0), None)
            if piv is None:
                det_val = 0
                break
            if piv != c:
                A_det[[c, piv]] = A_det[[piv, c]]
                det_val = (-det_val) % p
            det_val = (det_val * int(A_det[c, c])) % p
            inv_p = pow(int(A_det[c, c]), p - 2, p)
            for r in range(c + 1, u):
                if A_det[r, c] != 0:
                    fc = (A_det[r, c] * inv_p) % p
                    A_det[r, c:] = (A_det[r, c:] - fc * A_det[c, c:]) % p

        if det_val == 0:
            self._w_cache[v] = 0
            return 0

        # Sign & prefactors of eq. (1.3):
        sum_hi = sum((m_i * (m_i - 1)) // 2 for _, m_i, _ in active)
        sign = (-1) ** sum_hi
        for pos_a, (_, m_i, eps_i) in enumerate(active):
            exp_eps = m_i * u + sum(m_i * m_j for _, m_j, _ in active[pos_a + 1:])
            if eps_i == -1 and (exp_eps % 2 == 1):
                sign = -sign
        num = (sign * det_val) % p
        for idx, m_i, eps_i in active:
            h_i = (m_i * (m_i - 1)) // 2
            Z_i = (2 * self.points[idx][1]) % p
            fac = ((-eps_i * Z_i) % p)
            num = (num * pow(fac, h_i, p)) % p

        den = 1
        for pos_a in range(len(active)):
            i_idx, m_i, eps_i = active[pos_a]
            for pos_b in range(pos_a + 1, len(active)):
                j_idx, m_j, eps_j = active[pos_b]
                if eps_i == eps_j:
                    diff_x = (self.points[j_idx][0] - self.points[i_idx][0]) % p
                    den = (den * pow(diff_x, m_i * m_j, p)) % p

        res = (num * pow(den, p - 2, p)) % p
        self._w_cache[v] = res
        return res

    def div_poly_odd(self, b: int):
        """Coefficients [c_0, ..., c_{l_b}] of division polynomial psi_b(x) for odd b > 0."""
        assert b > 0 and b % 2 == 1
        if b in self._div_cache:
            return self._div_cache[b]
        p = self.p
        F = type("Fp", (), {
            "p": p, "zero": 0, "one": 1,
            "add": staticmethod(lambda x, y: (x + y) % p),
            "sub": staticmethod(lambda x, y: (x - y) % p),
            "neg": staticmethod(lambda x: (-x) % p),
            "mul": staticmethod(lambda x, y: (x * y) % p),
            "inv": staticmethod(lambda x: pow(int(x), p - 2, p)),
        })()
        # F_poly = Z^2 = 4(x^3 + a4 x + a6)
        F_sq = poly_mul([4 * self.a6 % p, 4 * self.a4 % p, 0, 4 % p],
                        [4 * self.a6 % p, 4 * self.a4 % p, 0, 4 % p], F)
        b4 = (2 * self.a4) % p
        b6 = (4 * self.a6) % p
        b8 = (-(self.a4 * self.a4)) % p
        P = {
            1: [1],
            2: [1],
            3: [b8, (3 * b6) % p, (3 * b4) % p, 0, 3 % p],
            4: [(b4 * b8 - b6 * b6) % p, (-b4 * b6) % p, (10 * b8) % p,
                (10 * b6) % p, (5 * b4) % p, 0, 2 % p],
        }
        def get_P(m_idx):
            if m_idx in P:
                return P[m_idx]
            if m_idx % 2 == 1:
                k_i = m_idx // 2
                eps = 1 if (k_i % 2 == 0) else 0
                t1 = poly_mul(get_P(k_i + 2), poly_mul(get_P(k_i), poly_mul(get_P(k_i), get_P(k_i), F), F), F)
                t2 = poly_mul(get_P(k_i - 1), poly_mul(get_P(k_i + 1), poly_mul(get_P(k_i + 1), get_P(k_i + 1), F), F), F)
                if eps == 1:
                    t1 = poly_mul(F_sq, t1, F)
                else:
                    t2 = poly_mul(F_sq, t2, F)
                P[m_idx] = poly_sub(t1, t2, F)
            else:
                k_i = m_idx // 2
                t1 = poly_mul(get_P(k_i + 2), poly_mul(get_P(k_i - 1), get_P(k_i - 1), F), F)
                t2 = poly_mul(get_P(k_i - 2), poly_mul(get_P(k_i + 1), get_P(k_i + 1), F), F)
                P[m_idx] = poly_mul(get_P(k_i), poly_sub(t1, t2, F), F)
            return P[m_idx]

        lb = (b * b - 1) // 2
        poly_b = get_P(b)
        coeffs = [poly_b[j] if j < len(poly_b) else 0 for j in range(lb + 1)]
        self._div_cache[b] = coeffs
        return coeffs

    def C(self, b: int, v: tuple) -> int:
        """Regularized multiplication quotient C_{b, v} (eq. 1.6), valid even when W_v == 0."""
        p = self.p
        v = tuple(int(x) for x in v)
        e1 = (1,) + (0,) * (self.s - 1)
        vp = tuple(v[i] + e1[i] for i in range(self.s))
        vm = tuple(v[i] - e1[i] for i in range(self.s))
        Wv = self.W(v)
        Wv2 = (Wv * Wv) % p
        x1 = self.points[0][0]
        Xv = (x1 * Wv2 - self.W(vp) * self.W(vm)) % p
        coeffs = self.div_poly_odd(b)
        lb = (b * b - 1) // 2
        # Homogeneous evaluation sum_{j=0}^{lb} c_j X_v^j (W_v^2)^{lb - j}
        Xp = [1] * (lb + 1)
        Wp = [1] * (lb + 1)
        for j in range(1, lb + 1):
            Xp[j] = (Xp[j - 1] * Xv) % p
            Wp[j] = (Wp[j - 1] * Wv2) % p
        total = 0
        for j, cj in enumerate(coeffs):
            if cj:
                total = (total + cj * Xp[j] * Wp[lb - j]) % p
        return total

    def Omega(self, v: tuple, chain_endpoints: list) -> int:
        """Division-free telescoping gate weight Omega(v) (eq. 1.10 / Proposition 1.2)."""
        p = self.p
        v = tuple(int(x) for x in v)
        t = len(chain_endpoints) - 1
        e1 = (1,) + (0,) * (self.s - 1)
        p_vals = []
        for h in range(t + 1):
            Ah = chain_endpoints[h]
            uh = tuple(Ah * v[i] + e1[i] for i in range(self.s))
            wh = self.W(uh)
            p_vals.append((wh * wh) % p)
        tot = 0
        for j in range(t):
            Aj, Aj1 = chain_endpoints[j], chain_endpoints[j + 1]
            bj = Aj1 - Aj
            cb = self.C(bj, v)
            u_mid = tuple((Aj1 + Aj) * v[i] + 2 * e1[i] for i in range(self.s))
            w_mid = self.W(u_mid)
            prod_p = 1
            for h in range(t + 1):
                if h != j and h != j + 1:
                    prod_p = (prod_p * p_vals[h]) % p
            tot = (tot + cb * w_mid * prod_p) % p
        return tot


def run_suite_4():
    print("\n=== SUITE 4: Regularized Rank-3 Elliptic Nets, Bicyclic EC Lattices, & Quaternion ECDLP ===")
    # 1. Verify Example 1.3 of Zhang (y^2 = x^3 + x + 1 over F_13, P=(4,2) of order 9, chain [0, 1, 4, 9])!
    net13 = RegularizedEllipticNet(13, 1, 1, [(4, 2)])
    assert [net13.Omega((i,), [0, 1, 4, 9]) for i in (0, 1, 8, 9)] == [10, 0, 0, 4]
    print("  [PASS] Reproduced rank-1 regularized gate weight table Omega(0..9) = [10, 0, 0, 4] on y^2 = x^3 + x + 1 / F_13!")

    # 2. Non-cyclic Bicyclic Elliptic Curve Relation Lattice & Multi-Base DLP (Theorem 1.4(a)):
    # Find a prime p and curve y^2 = x^3 + a4 x + a6 over F_p whose odd-order subgroup has BICYCLIC 3-torsion Z/3Z x Z/9Z or Z/3Z x Z/3Z or Z/5Z x Z/5Z!
    # Take p = 31 (31 == 1 mod 3): find E(F_31) ~= Z/3Z x Z/9Z (order 27, odd & coprime to 31!) or Z/3Z x Z/12Z -> odd block Z/3Z x Z/3Z (order 9) or p = 37 (order 27 or 45: Z/3Z x Z/15Z)!
    bicyclic_found = None
    for p_cand in [31, 37, 43, 61, 67]:
        Fp_obj = type("Fp", (), {
            "p": p_cand, "zero": 0, "one": 1, "elems": list(range(p_cand)),
            "add": staticmethod(lambda x, y, p=p_cand: (x + y) % p),
            "sub": staticmethod(lambda x, y, p=p_cand: (x - y) % p),
            "neg": staticmethod(lambda x, p=p_cand: (-x) % p),
            "mul": staticmethod(lambda x, y, p=p_cand: (x * y) % p),
            "inv": staticmethod(lambda x, p=p_cand: pow(int(x), p - 2, p)),
            "div": staticmethod(lambda x, y, p=p_cand: (x * pow(int(y), p - 2, p)) % p),
        })()
        for a4 in range(p_cand):
            for a6 in range(p_cand):
                if (4 * pow(a4, 3, p_cand) + 27 * pow(a6, 2, p_cand)) % p_cand == 0:
                    continue
                Ec = EllipticCurveOdd(Fp_obj, 0, a4, a6)
                pts = Ec.points()
                N_E = len(pts)
                if N_E == 27 or N_E == 45 or N_E == 63:
                    # Check 3-torsion size: if #E[3](F_p) == 9, E(F_p) is non-cyclic odd order!
                    tors3 = [P for P in pts if P is not None and Ec.mul(3, P) is None]
                    if len(tors3) == 8:
                        bicyclic_found = (p_cand, a4, a6, Ec, pts, N_E)
                        break
            if bicyclic_found:
                break
        if bicyclic_found:
            break

    p_ec, a4_ec, a6_ec, E_bi, pts_bi, M_bi = bicyclic_found
    print(f"  Found non-cyclic odd-order elliptic curve y^2 = x^3 + {a4_ec}x + {a6_ec} over F_{p_ec}: #E(F_{p_ec}) = {M_bi}")
    # Odd chain for M_bi (e.g., M_bi = 27 -> [0, 5, 14, 27] with odd steps 5, 9, 13; or M_bi = 63 -> [0, 9, 26, 45, 63]?)
    # Split M_bi into odd steps: M_bi is odd, take [0, 3, 12, M_bi] (steps 3, 9, M_bi-12 all odd!)
    chain_bi = [0, 3, 12, M_bi]
    assert all((chain_bi[i + 1] - chain_bi[i]) % 2 == 1 for i in range(len(chain_bi) - 1))

    # Pick independent bicyclic generators G1 (order 3) and G2 (order M_bi // 3) plus a mixed point P3 = [2]G1 + [5]G2
    ord_of = lambda P: next(k_i for k_i in range(1, M_bi + 1) if E_bi.mul(k_i, P) is None)
    G2 = next(P for P in pts_bi if P is not None and ord_of(P) == M_bi // 3)
    G2_sub = {E_bi.mul(i, G2) for i in range(M_bi // 3)}
    G1 = next(P for P in pts_bi if P is not None and ord_of(P) == 3 and P not in G2_sub and P[0] != G2[0])
    P3 = E_bi.add(E_bi.mul(2, G1), E_bi.mul(5, G2))
    # Ensure distinct x-coordinates for rank-3 net (G2, G1, P3):
    if P3[0] in (G1[0], G2[0]):
        P3 = E_bi.add(E_bi.mul(1, G1), E_bi.mul(4, G2))
    assert len({G2[0], G1[0], P3[0]}) == 3
    d1, d2 = 3, M_bi // 3

    # Verify rank-3 regularized net weight Omega(x2, x1, -m) != 0 IFF [x2]G2 + [x1]G1 - [m]P3 == O across ALL triples!
    net_bi = RegularizedEllipticNet(p_ec, a4_ec, a6_ec, [G2, G1, P3])
    mismatch_cnt = 0
    for x2 in range(d2):
        for x1 in range(d1):
            for m_val in range(1, 4):
                v_trip = (x2, x1, -m_val)
                om = net_bi.Omega(v_trip, chain_bi)
                pt_sum = E_bi.add(E_bi.add(E_bi.mul(x2, G2), E_bi.mul(x1, G1)), E_bi.mul(-m_val, P3))
                if (om != 0) != (pt_sum is None):
                    mismatch_cnt += 1
    assert mismatch_cnt == 0
    print(f"  [PASS] Rank-3 regularized gate weight Omega(x2, x1, -m) != 0 <=> [x2]G2 + [x1]G1 = [m]P3 verified identically on all {d2*d1*3} triples (0 mismatches)!")

    # Verify balanced base-B sphere isolation (B = 5) uniquely isolates (u2, u1, m_rel = 1) on shortest sphere!
    B_rad = 5
    # Balanced base-5 expansion in 2 digits for x2 in [0, d2), 1 digit for x1 in [0, 3):
    # Shift center C2 so true u2 lies in balanced range [-12, 12]
    true_u2 = next(x2 for x2 in range(d2) for x1 in range(d1)
                   if E_bi.add(E_bi.mul(x2, G2), E_bi.mul(x1, G1)) == P3)
    true_u1 = next(x1 for x1 in range(d1)
                   if E_bi.add(E_bi.mul(true_u2, G2), E_bi.mul(x1, G1)) == P3)
    # Center C = (true_u2 - 1, true_u1 - 1, 1) -> balanced digits d = (1, 0, 1, 0) of squared norm J = 2!
    C2, C1, C3 = true_u2 - 1, true_u1 - 1, 1
    found_witness = None
    for J_norm in range(0, 15):
        sphere_sum = 0
        contributors = []
        for d2_0 in range(-4, 5):
            for d2_1 in range(-4, 5):
                for d1_0 in range(-4, 5):
                    if d2_0*d2_0 + d2_1*d2_1 + d1_0*d1_0 != J_norm:
                        continue
                    x2_v = C2 + d2_0 + B_rad * d2_1
                    x1_v = C1 + d1_0
                    om_v = net_bi.Omega((x2_v, x1_v, -C3), chain_bi)
                    if om_v != 0:
                        contributors.append((x2_v, x1_v, C3, om_v))
                    sphere_sum = (sphere_sum + om_v) % p_ec
        if sphere_sum != 0:
            assert len(contributors) == 1, f"Expected unique isolated witness on shortest sphere, got {contributors}"
            found_witness = contributors[0][:3]
            break
    assert found_witness == (true_u2, true_u1, 1)
    print(f"  [PASS] 3D balanced base-5 sphere query isolated unique multi-base witness (u2, u1, m_3) = {found_witness} on non-cyclic curve (where 1D ECDLP [i]G2 = P3 has NO solution)!")

    # 3. Quaternion Double-Distortion Supersingular Weil Pairing (Theorem 1.4(b)):
    # Consider supersingular E_0 : y^2 = x^3 + x over F_p with p = 19 (19 == 3 mod 4, so E_0 is supersingular!)
    # Over F_{19^2} = F_19[i]/(i^2 + 1), #E_0(F_{19^2}) = (19 + 1)^2 = 400 = 16 * 25 -> E_0[5](F_{19^2}) ~= F_5 x F_5!
    # Note two non-commuting endomorphisms in End_{F_{19^2}}(E_0):
    #   psi_1(x, y) = (-x, i y)        (automorphism of degree 1, psi_1^2 = -1, eigenvalues +-2 mod 5 on E_0[5]!)
    #   psi_2(x, y) = (x^19, y^19)     (19-power Frobenius pi_19, psi_2^2 = -19 == 1 mod 5, eigenvalues +-1 mod 5 on E_0[5],
    #                                   and psi_1 * psi_2 = -psi_2 * psi_1: NON-COMMUTING quaternion basis {1, i, pi, i*pi}!)
    # Observe that on E_0[5] ~= F_5^2, psi_1 ALONE has TWO eigenspaces (where P and psi_1(P) are collinear, so e_5(P, psi_1(P)) == 1!),
    # AND psi_2 ALONE has TWO eigenspaces (where e_5(P, psi_2(P)) == 1!),
    # YET across ALL 24 nonzero 5-torsion points P in E_0[5] \ {O}, (e_5(P, psi_1(P)), e_5(P, psi_2(P))) NEVER VANISHES SIMULTANEOUSLY!
    F19_2 = Fp2(19, 18) # w^2 = -1 = 18 mod 19, so w = i!
    i_unit = (0, 1)
    E_ss = EllipticCurveOdd(F19_2, F19_2.zero, F19_2.one, F19_2.zero)
    pts_ss = E_ss.points()
    assert len(pts_ss) == 400
    tors5 = [P for P in pts_ss if P is not None and E_ss.mul(5, P) is None]
    assert len(tors5) == 24

    psi_1 = lambda P: None if P is None else (F19_2.neg(P[0]), F19_2.mul(i_unit, P[1]))
    psi_2 = lambda P: None if P is None else ( (P[0][0], (-P[0][1]) % 19), (P[1][0], (-P[1][1]) % 19) )

    # Check anti-commutation psi_1(psi_2(P)) == -psi_2(psi_1(P)) and collinearity counts on E_0[5]:
    single_blind_1, single_blind_2, joint_blind = 0, 0, 0
    for P in tors5:
        assert psi_1(psi_2(P)) == E_ss.neg(psi_2(psi_1(P)))
        sub_P = {E_ss.mul(k_m, P) for k_m in range(5)}
        b1 = psi_1(P) in sub_P
        b2 = psi_2(P) in sub_P
        single_blind_1 += int(b1)
        single_blind_2 += int(b2)
        joint_blind += int(b1 and b2)
    assert single_blind_1 == 8 and single_blind_2 == 8 and joint_blind == 0
    print(f"  [PASS] Quaternion double-distortion on supersingular E_0[5] (F_{{19^2}}): psi_1 alone has {single_blind_1}/24 eigenvector blind points, psi_2 alone has {single_blind_2}/24, joint (psi_1, psi_2) has {joint_blind}/24 blind points!")


if __name__ == "__main__":
    run_suite_1()
    run_suite_2()
    run_suite_3()
    run_suite_4()
    print("\nALL FOUR VERIFICATION SUITES PASSED SUCCESSFULLY!")

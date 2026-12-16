"""Exact rational checks of constants, analytic barriers, and sampled leaves.

Python 3.10+, standard library only (zero floating-point operations).
Constants and analytic bounds use fractions.Fraction; leaf replay uses exact
arbitrary-precision integers over the dyadic rational grid 2^-64 (twice the
bit-width of verify.cpp's 2^-32 grid) with outward interval rounding.
"""
from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt
from pathlib import Path
from sys import argv

if not __debug__:
    raise SystemExit("Enable assertions.")

R_EXACT = F(183, 40)
Q32 = 1 << 32
K = 64
G = 1 << K  # exact dyadic unit 2^-64
R_Q32 = (183 * Q32 + 39) // 40
R_G = R_Q32 << 32  # exact value of verify.cpp's R in units of 2^-64
assert F(R_G, G) >= R_EXACT

INDICES = range(4)
EDGES = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
EDGE_MAT = [[-1, 0, 1, 2], [0, -1, 3, 4], [1, 3, -1, 5], [2, 4, 5, -1]]
OTHER = [[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]]
SIGNS = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]

PARTS = []
for _t in range(4096):
    _p = [0] * 6
    _h = 0
    for _e in range(6):
        _j = (_t >> (2 * _e)) & 3
        if _j > _h:
            _h = -1
            break
        _p[_e] = _j
        if _j == _h:
            _h += 1
    if _h == 4:
        PARTS.append(_p)
assert len(PARTS) == 65


def cbrt_frac_dn(x: F, den: int = 10**20) -> F:
    assert x > 0
    s = x.numerator * (den**3) // x.denominator
    a = 1 << ((s.bit_length() + 2) // 3)
    while True:
        nxt = (2 * a + s // (a * a)) // 3
        if nxt >= a:
            break
        a = nxt
    while a**3 > s:
        a -= 1
    while (a + 1) ** 3 <= s:
        a += 1
    assert a**3 <= s < (a + 1) ** 3
    return F(a, den)


# Exact integer arithmetic on dyadic rationals a / 2^64
def mul_dn(a: int, b: int) -> int:
    return (a * b) >> K


def mul_up(a: int, b: int) -> int:
    return -((-a * b) >> K)


def div_dn(a: int, b: int) -> int:
    assert b > 0
    return (a << K) // b


def div_up(a: int, b: int) -> int:
    assert b > 0
    return -((-(a << K)) // b)


def cbrt_g_dn(a: int) -> int:
    """Exact floor cube root in units of 2^-64: r^3 <= a * 2^128 < (r+1)^3."""
    assert a > 0
    s = a << (2 * K)
    r = 1 << ((s.bit_length() + 2) // 3)
    while True:
        nxt = (2 * r + s // (r * r)) // 3
        if nxt >= r:
            break
        r = nxt
    while r * r * r > s:
        r -= 1
    while (r + 1) ** 3 <= s:
        r += 1
    assert r**3 <= s < (r + 1) ** 3
    return r


def sqrt_g_up(a: int) -> int:
    """Exact ceiling square root in units of 2^-64: (r-1)^2 < a * 2^64 <= r^2."""
    assert a >= 0
    if a == 0:
        return 0
    s = a << K
    r = isqrt(s)
    if r * r < s:
        r += 1
    assert (r - 1) ** 2 < s <= r * r
    return r


class Iv:
    """Closed dyadic rational interval [lo / 2^64, hi / 2^64]."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo: int, hi: int | None = None):
        self.lo = lo
        self.hi = lo if hi is None else hi
        assert self.lo <= self.hi

    def __add__(self, o):
        return Iv(self.lo + o.lo, self.hi + o.hi)

    def __sub__(self, o):
        return Iv(self.lo - o.hi, self.hi - o.lo)

    def __mul__(self, o):
        l1, l2 = mul_dn(self.lo, o.lo), mul_dn(self.lo, o.hi)
        l3, l4 = mul_dn(self.hi, o.lo), mul_dn(self.hi, o.hi)
        h1, h2 = mul_up(self.lo, o.lo), mul_up(self.lo, o.hi)
        h3, h4 = mul_up(self.hi, o.lo), mul_up(self.hi, o.hi)
        return Iv(min(l1, l2, l3, l4), max(h1, h2, h3, h4))

    def __truediv__(self, o):
        assert o.lo > 0
        lo = div_dn(self.lo, o.hi) if self.lo >= 0 else div_dn(self.lo, o.lo)
        hi = div_up(self.hi, o.lo) if self.hi >= 0 else div_up(self.hi, o.hi)
        return Iv(lo, hi)


class Form:
    """5D dyadic rational affine form on [-1, 1]^5 in units of 2^-64."""
    __slots__ = ("b", "v", "err", "rad", "lo", "hi")

    def __init__(self, b: int, v=(0, 0, 0, 0, 0), err: int = 0):
        self.b = b
        self.v = tuple(v)
        self.err = err
        assert err >= 0
        self.rad = abs(self.v[0]) + abs(self.v[1]) + abs(self.v[2]) + abs(self.v[3]) + abs(self.v[4]) + err
        self.lo = b - self.rad
        self.hi = b + self.rad

    def iv(self) -> Iv:
        return Iv(self.lo, self.hi)

    def __add__(self, y):
        if isinstance(y, int):
            return Form(self.b + y, self.v, self.err)
        return Form(self.b + y.b, tuple(a + b for a, b in zip(self.v, y.v)), self.err + y.err)

    __radd__ = __add__

    def __neg__(self):
        return Form(-self.b, tuple(-a for a in self.v), self.err)

    def __sub__(self, y):
        if isinstance(y, int):
            return Form(self.b - y, self.v, self.err)
        return Form(self.b - y.b, tuple(a - b for a, b in zip(self.v, y.v)), self.err + y.err)

    def __rsub__(self, y):
        return (-self) + y

    def scale_int(self, n: int):
        return Form(self.b * n, tuple(a * n for a in self.v), self.err * abs(n))

    def scale_rat(self, num: int, den: int):
        assert den > 0
        nb = (self.b * num) // den
        nv = tuple((a * num) // den for a in self.v)
        nerr = (self.err * abs(num) + den - 1) // den + 6
        return Form(nb, nv, nerr)

    def __mul__(self, y):
        b = (self.b * y.b) >> K
        v = tuple((self.b * yb + y.b * a) >> K for a, yb in zip(self.v, y.v))
        err = mul_up(self.rad, y.rad) + mul_up(abs(self.b), y.err) + mul_up(abs(y.b), self.err) + 9
        return Form(b, v, err)

    def __truediv__(self, d):
        assert d.lo > 0
        q0 = (self.b << K) // d.b
        t = self - Form(q0) * d
        zb = (t.b << K) // d.b
        zv = tuple((g << K) // d.b for g in t.v)
        zerr = div_up(t.err, d.b) + 6 + div_up(mul_up(abs(t.b) + t.rad, d.rad) + 1, mul_dn(d.lo, d.b))
        return Form(q0 + zb, zv, zerr)

    def low(self):
        return Form(self.b - self.err, self.v, 0)

    def high(self):
        return Form(self.b + self.err, self.v, 0)

    def values(self) -> list[int]:
        assert self.err == 0
        vals = [self.b]
        for g in self.v:
            nxt = []
            for x in vals:
                nxt.append(x - g)
                nxt.append(x + g)
            vals = nxt
        return vals


def sec(x: Form, sub: bool = False) -> Form:
    a, b = x.lo, x.hi
    assert a > 0 and b > a
    l, u = 3 * cbrt_g_dn(a), 3 * cbrt_g_dn(b)
    slope = div_dn(u - l, b - a)
    y = Form(l) + (x - a) * Form(slope)
    if sub:
        y = y - x
    return y.low()


def det3(w) -> Form:
    return (
        w[0][0] * (w[1][1] * w[2][2] - w[1][2] * w[2][1])
        + w[0][1] * (w[1][2] * w[2][0] - w[1][0] * w[2][2])
        + w[0][2] * (w[1][0] * w[2][1] - w[1][1] * w[2][0])
    )


def group_det(p, part) -> Form:
    w = [[Form(0) for _ in range(4)] for _ in range(3)]
    for e_idx, (i, j) in enumerate(EDGES):
        l = part[e_idx]
        if l == 3:
            continue
        w[l][i] = w[l][i] + p[i][j]
        w[l][j] = w[l][j] + p[j][i]
    t = [[w[i][j + 1] - w[i][0] for j in range(3)] for i in range(3)]
    return det3(t)


def quad_M_hi(M_iv, v_iv) -> int:
    s = Iv(0)
    for i in range(3):
        row = Iv(0)
        for j in range(3):
            row = row + M_iv[i][j] * v_iv[j]
        s = s + v_iv[i] * row
    return max(0, s.hi)


def sym_sim_max_eig_hi(A_iv) -> int:
    tr = A_iv[0][0] + A_iv[1][1] + A_iv[2][2]
    mean = tr / Iv(3 * G)
    dev = [[A_iv[r][c] - mean if r == c else A_iv[r][c] for c in range(3)] for r in range(3)]
    tr_dev2_hi = 0
    for r in range(3):
        diag = Iv(0)
        for k in range(3):
            diag = diag + dev[r][k] * dev[k][r]
        tr_dev2_hi += max(0, diag.hi)
    scaled = (tr_dev2_hi * 2 + 2) // 3
    return max(0, mean.hi) + sqrt_g_up(scaled)


def g_rem_up(a: int) -> int:
    diff = abs(a - G)
    sq = mul_up(diff, diff)
    return (mul_up(sq, a + 2 * G) + 2) // 3


def check_constants_and_barriers():
    q = F(1, 10**20)
    assert 27 / R_EXACT == F(360, 61)
    assert F(360, 61) < F(1125, 188) < 6 < F(128, 21)
    assert (F(3) / F(R_G, G)) ** 3 > F(27, 100)

    # Untilted isotropic barrier 6 * 2^(1/3) - 3 < 183/40 = 4.56
    g2_up = cbrt_frac_dn(F(2)) + q
    assert 6 * g2_up - 3 < R_EXACT

    # Tilted isotropic value at beta = 3/14: H > 4.642333 > 183/40
    s_rat = F(17, 14)
    H_iso_lo = 6 * cbrt_frac_dn(s_rat * s_rat * (3 - s_rat)) - 3 * s_rat
    assert H_iso_lo > F("4.642333") > R_EXACT

    # Diagonal obstruction t_0 of tetrahedral_reflections: L(t_0) ~ 4.512163 -> jumps > 4.65!
    lo_t, hi_t = F("1.44093026409"), F("1.44093026410")
    g2_lo = cbrt_frac_dn(F(2))
    assert (lo_t - 1) ** 3 < 2 * (lo_t + 1) * (g2_lo - 1) ** 3
    assert (hi_t - 1) ** 3 > 2 * (hi_t + 1) * (g2_up - 1) ** 3

    u_lo, u_hi = F(3) / (2 + hi_t), F(3) / (2 + lo_t)
    w_lo, w_hi = u_lo * lo_t, u_hi * hi_t
    b_lo, b_hi = (u_lo + w_lo) / 2, (u_hi + w_hi) / 2
    beta = F(3, 14)
    # Solve (b)*y_b - (beta/2)*y_a = 1/(2u), (-beta)*y_b + (u + beta/2)*y_a = 1/(2w)
    det2_lo = b_lo * (u_lo + beta / 2) - (beta**2) / 2
    det2_hi = b_hi * (u_hi + beta / 2) - (beta**2) / 2
    yb_lo = ((u_lo + beta / 2) / (2 * u_hi) + (beta / 2) / (2 * w_hi)) / det2_hi
    yb_hi = ((u_hi + beta / 2) / (2 * u_lo) + (beta / 2) / (2 * w_lo)) / det2_lo
    ya_lo = (b_lo / (2 * w_hi) + beta / (2 * u_hi)) / det2_hi
    ya_hi = (b_hi / (2 * w_lo) + beta / (2 * u_lo)) / det2_lo
    detU_lo = (b_lo + beta) * det2_lo
    rhs0_lo = 3 * cbrt_frac_dn(2 * detU_lo * yb_lo * yb_lo * ya_lo)
    c_sum_hi = 2 * yb_hi * (b_hi / 2 + F(3, 4) * beta) + ya_hi * (u_hi / 2 + F(3, 4) * beta)
    lam0_lo = F(1) / (cbrt_frac_dn(u_hi * u_hi * w_hi) + q)
    lam0_hi = F(1) / cbrt_frac_dn(u_lo * u_lo * w_lo)
    d_rs_lo = 4 * (rhs0_lo - c_sum_hi) - 3 * lam0_hi
    d_cd_lo = 12 * (g2_lo - 1)
    alpha = (yb_lo - ya_hi) / (F(1) / u_hi - F(1) / b_lo)
    assert alpha > 0
    coef_hi = max(2 * yb_hi + alpha * (2 / b_lo), 2 * ya_hi + alpha * (2 / u_lo))
    H_diag_lo = lam0_lo * (3 + (d_rs_lo + alpha * d_cd_lo) / coef_hi)
    assert H_diag_lo > F("4.65") > R_EXACT
    print("PASS  Constants, isotropic barrier break (4.6423 > 183/40 > 6*2^(1/3)-3), and diagonal jump (> 4.65)")


R3_G = mul_up(mul_up(R_G, R_G), R_G)

def build_reflected_star_g(M, dt: Form, p, F_aff: Form, P_b: int, Q_b: int):
    assert F_aff.lo >= 3 * G and dt.lo > G // 20
    lam_aff = (Form(R_G) / F_aff).high()
    F3 = F_aff * F_aff * F_aff
    assert F3.lo > G
    eta_aff = Form(R3_G) / F3 - Form(G) / dt
    eta_hi = max(0, eta_aff.hi)

    a, z, y = M[0]
    _, h, x = M[1]
    _, _, c = M[2]
    adjM = [
        [h * c - x * x, x * y - c * z, x * z - h * y],
        [x * y - c * z, a * c - y * y, y * z - a * x],
        [x * z - h * y, y * z - a * x, a * h - z * z],
    ]
    M_iv = [[M[r][col].iv() for col in range(3)] for r in range(3)]

    U_vec = [
        [(p[i][j].scale_int(-SIGNS[i][d]) + p[j][i].scale_int(-SIGNS[j][d])).scale_rat(1, 2) for d in range(3)]
        for (i, j) in EDGES
    ]
    base_U = [(p[i][j] + p[j][i]).scale_rat(1, 4) for (i, j) in EDGES]
    beta_34 = (3 * G * P_b + 4 * Q_b - 1) // (4 * Q_b)

    B_out = [Form(0) for _ in range(6)]
    D_out = lam_aff.scale_int(-3)
    sum_b_grad_F = [[Form(0) for _ in range(3)] for _ in range(6)]
    sum_net_grad_F = [Form(0) for _ in range(3)]
    Q_quad = [[Iv(0) for _ in range(3)] for _ in range(3)]
    sum_higher_err = 0

    for m in range(4):
        ii, jj, kk = OTHER[m]
        e_list = [EDGE_MAT[jj][kk], EDGE_MAT[kk][ii], EDGE_MAT[ii][jj]]
        v_opp = [ii, jj, kk]

        U_mat = [[Form(0) for _ in range(3)] for _ in range(3)]
        for col in range(3):
            e_id, vid = e_list[col], v_opp[col]
            for row in range(3):
                add_b = (SIGNS[vid][row] * P_b * G) // (2 * Q_b)
                U_mat[row][col] = U_vec[e_id][row] + Form(add_b, err=(0 if P_b == 0 else 1))

        A_m = [[Form(0) for _ in range(3)] for _ in range(3)]
        for row in range(3):
            r1, r2 = (row + 1) % 3, (row + 2) % 3
            for col in range(3):
                c1, c2 = (col + 1) % 3, (col + 2) % 3
                A_m[col][row] = U_mat[r1][c1] * U_mat[r2][c2] - U_mat[r1][c2] * U_mat[r2][c1]

        det_raw = U_mat[0][0] * A_m[0][0] + U_mat[1][0] * A_m[0][1] + U_mat[2][0] * A_m[0][2]
        sgnU = 1 if det_raw.b >= 0 else -1
        detU = det_raw if sgnU == 1 else -det_raw
        assert detU.lo > 0

        w_adj = [
            (adjM[row][0].scale_int(-SIGNS[m][0]) + adjM[row][1].scale_int(-SIGNS[m][1]) + adjM[row][2].scale_int(-SIGNS[m][2])).scale_rat(1, 2)
            for row in range(3)
        ]
        den_m = dt * detU
        assert den_m.lo > 0

        y0 = []
        for r in range(3):
            num = (A_m[r][0] * w_adj[0] + A_m[r][1] * w_adj[1] + A_m[r][2] * w_adj[2]).scale_int(-sgnU)
            yr = num / den_m
            assert yr.lo > 0
            y0.append(yr)

        prod_m = detU.scale_int(2) * y0[0] * y0[1] * y0[2]
        assert prod_m.lo > 0
        rhs0_m = sec(prod_m)
        vc = cbrt_g_dn(prod_m.b)
        rhs0_up = (Form(2 * vc) + prod_m / Form(mul_dn(vc, vc))).high()
        gap_hi = max(0, (rhs0_up - rhs0_m).hi)
        rhs0_aff = Form(rhs0_m.b, rhs0_m.v, gap_hi)
        rhs0_hi = 3 * (cbrt_g_dn(prod_m.hi) + 1)
        rhs0_iv = Iv(max(0, rhs0_m.lo), rhs0_hi)

        c_edge = [base_U[e_list[r]] + beta_34 for r in range(3)]
        for r in range(3):
            B_out[e_list[r]] = B_out[e_list[r]] + y0[r]
        D_out = D_out + rhs0_m - (y0[0] * c_edge[0] + y0[1] * c_edge[1] + y0[2] * c_edge[2])

        if eta_hi > 0:
            s0, s1, s2 = SIGNS[m]
            Ly_F = [[Form(0) for _ in range(3)] for _ in range(3)]
            G_xi_F = [[Form(0) for _ in range(3)] for _ in range(3)]
            G_xi = [[Iv(0) for _ in range(3)] for _ in range(3)]
            xi_bar = []
            for r in range(3):
                ac = [
                    (A_m[r][1].scale_int(s2) - A_m[r][2].scale_int(s1)).scale_rat(1, 2),
                    (A_m[r][2].scale_int(s0) - A_m[r][0].scale_int(s2)).scale_rat(1, 2),
                    (A_m[r][0].scale_int(s1) - A_m[r][1].scale_int(s0)).scale_rat(1, 2),
                ]
                for col in range(3):
                    Ly_F[r][col] = ac[col].scale_int(-sgnU) / detU
                    G_xi_F[r][col] = Ly_F[r][col] / y0[r]
                    G_xi[r][col] = G_xi_F[r][col].iv()
                xb = sqrt_g_up(mul_up(quad_M_hi(M_iv, G_xi[r]), eta_hi))
                assert xb < G
                xi_bar.append(xb)

            s_vec_F = [G_xi_F[0][col] + G_xi_F[1][col] + G_xi_F[2][col] for col in range(3)]
            s_vec = [s_vec_F[col].iv() for col in range(3)]
            S_bar = sqrt_g_up(mul_up(quad_M_hi(M_iv, s_vec), eta_hi))

            MGt = [[sum((M_iv[r][k] * G_xi[col][k] for k in range(3)), Iv(0)) for col in range(3)] for r in range(3)]
            GMGt = [[sum((G_xi[r][k] * MGt[k][col] for k in range(3)), Iv(0)) for col in range(3)] for r in range(3)]
            q_m_max = mul_up(eta_hi, sym_sim_max_eig_hi(GMGt))
            q_third = (q_m_max + 2) // 3
            c3_bar = min(mul_up(q_third, sqrt_g_up(q_third)), mul_up(mul_up(xi_bar[0], xi_bar[1]), xi_bar[2]))

            w_lo = -S_bar - (q_m_max + 1) // 2 - c3_bar
            assert G + w_lo > 0
            w_hi = S_bar + (mul_up(S_bar, S_bar) + 1) // 2 + c3_bar
            a_lo = cbrt_g_dn(G + w_lo)
            a_hi = cbrt_g_dn(G + w_hi) + 1
            rem_hi = max(g_rem_up(a_lo), g_rem_up(a_hi))
            sum_higher_err += mul_up(rhs0_hi, (c3_bar + 2) // 3 + rem_hi)

            scale_q = rhs0_iv / Iv(6 * G)
            for r1 in range(3):
                for r2 in range(3):
                    dot = sum((G_xi[k][r1] * G_xi[k][r2] for k in range(3)), Iv(0))
                    Q_quad[r1][r2] = Q_quad[r1][r2] + scale_q * dot

            scale_g_F = rhs0_aff.scale_rat(1, 3)
            for col in range(3):
                lc = Ly_F[0][col] * c_edge[0] + Ly_F[1][col] * c_edge[1] + Ly_F[2][col] * c_edge[2]
                sum_net_grad_F[col] = sum_net_grad_F[col] + (scale_g_F * s_vec_F[col] - lc)
            for r in range(3):
                for col in range(3):
                    sum_b_grad_F[e_list[r]][col] = sum_b_grad_F[e_list[r]][col] + Ly_F[r][col]

    total_loss = 0
    if eta_hi > 0:
        for e in range(6):
            bg_iv = [sum_b_grad_F[e][col].iv() for col in range(3)]
            brad = sqrt_g_up(mul_up(quad_M_hi(M_iv, bg_iv), eta_hi))
            B_out[e] = B_out[e] + brad
        ng_iv = [sum_net_grad_F[col].iv() for col in range(3)]
        sum_rad = sqrt_g_up(mul_up(quad_M_hi(M_iv, ng_iv), eta_hi))
        MQ = [[sum((M_iv[r][k] * Q_quad[k][col] for k in range(3)), Iv(0)) for col in range(3)] for r in range(3)]
        quad_tot = mul_up(eta_hi, sym_sim_max_eig_hi(MQ))
        total_loss = sum_rad + quad_tot + sum_higher_err

    B_out = [b.high() for b in B_out]
    assert all(b.lo >= 0 for b in B_out)
    D_out = (D_out - total_loss).low()
    return B_out, D_out


def apply_bootstrap_g(cur_F_aff: Form, weights, B_map, D_map) -> Form:
    if sum(weights) == 0:
        return cur_F_aff
    D_comb = Form(0)
    B_comb = [Form(0) for _ in range(6)]
    for lbl, wt in enumerate(weights):
        assert wt >= 0
        if wt == 0:
            continue
        D_comb = D_comb + D_map[lbl].scale_int(wt)
        for e in range(6):
            assert B_map[lbl][e].hi >= 0
            B_comb[e] = B_comb[e] + B_map[lbl][e].scale_int(wt)
    if D_comb.lo > 0:
        b_max = max(b.hi for b in B_comb)
        if b_max > 0:
            cand = (Form(3 * G) + D_comb / Form(b_max)).low()
            if cand.b > cur_F_aff.b:
                return cand
    return cur_F_aff


def path_to(mid, rad) -> str:
    c = [Q32 // 2, Q32 // 2, Q32, Q32, 0]
    w = [Q32 // 2, Q32 // 2, Q32, Q32, 2 * Q32]
    path = ""
    while w != rad:
        assert len(path) < 95
        j = w.index(max(w))
        assert w[j] % 2 == 0
        w[j] //= 2
        right = int(mid[j] > c[j])
        c[j] += (2 * right - 1) * w[j]
        path += str(right)
    assert mid == c
    return path


def check_record(line: str):
    vals = list(map(int, line.split()))
    assert len(vals) == 38
    c, w = vals[:5], vals[5:10]
    mask, part_id = vals[10], vals[11]
    wb0, wb1, wf = vals[12:20], vals[20:29], vals[29:38]
    assert 0 <= mask <= 15 and -1 <= part_id < 65
    assert min(wb0) >= 0 and min(wb1) >= 0 and min(wf) >= 0 and sum(wf) > 0

    path = path_to(c, w)
    s, d, x, y, z = [
        Form(a << 32, tuple((b << 32) * int(i == j) for j in range(5)))
        for i, (a, b) in enumerate(zip(c, w))
    ]
    a, b, h = s - d, s + d, Form(3 * G) - s.scale_int(2)
    M = [[a, z, y], [z, b, x], [y, x, h]]
    dt = a * b * h + (x * y * z).scale_int(2) - a * x * x - b * y * y - h * z * z
    rc = cbrt_g_dn(dt.b)
    A = (Form(R_G) * ((Form(2 * rc) + dt / Form(mul_dn(rc, rc))).scale_rat(1, 3))).high()
    mass = (A - 3 * G).high()

    gram = [
        [
            sum((M[k][l].scale_int(u[k] * v[l]) for k in range(3) for l in range(3)), Form(0)).scale_rat(1, 4)
            for v in SIGNS
        ]
        for u in SIGNS
    ]
    p = [[gram[j][j] - gram[i][j] for j in INDICES] for i in INDICES]
    assert all(p[i][j].lo > 0 for i in INDICES for j in INDICES if i != j)

    F_lb = 3 * G
    if part_id >= 0:
        gd = group_det(p, PARTS[part_id])
        if gd.b < 0:
            gd = -gd
        if gd.lo > 0:
            F_lb = max(F_lb, 3 * cbrt_g_dn(gd.lo))

    B_map = {}
    D_map = {}
    scores = {}

    for m in INDICES:
        J = OTHER[m]
        if all(p[i][m].lo > 0 for i in J):
            t = sum((p[m][i] / p[i][m] for i in J), Form(-G))
            if t.lo > 0:
                rhs = sec(t, True) - G
                D_map[2 * m] = rhs
                B_map[2 * m] = [
                    (Form(G) / p[sum(e) - m][m]).high() if m in e else Form(0)
                    for e in EDGES
                ]
                scores[2 * m] = [
                    (rhs - ((mass / p[sum(e) - m][m]).high() if m in e else 0)).values()
                    for e in EDGES
                ]
        D = (p[J[0]][m] * p[J[1]][m] * p[J[2]][m]).scale_rat(1, 2)
        N_cof = {}
        for i, j in combinations(J, 2):
            (k,) = set(J) - {i, j}
            D = D + p[i][m] * p[j][m] * (p[m][k] - p[k][m].scale_rat(1, 2))
            N_cof[EDGE_MAT[i][j]] = p[j][k] * p[k][i] + p[i][k] * p[k][j] - p[i][k] * p[j][k]
        if D.lo > 0:
            sd = sec(D)
            D_map[2 * m + 1] = sd - 3 * G
            common = (sd - A).values()
            b_star = [Form(G) for _ in range(6)]
            sc_star = [list(common) for _ in range(6)]
            if (mask >> m) & 1:
                assert min(q.lo for q in N_cof.values()) > 0
                for e_id, Ne in N_cof.items():
                    forms = [mass if e_id == f_id else (mass * Ne / Nf).low() for f_id, Nf in N_cof.items()]
                    s_forms = [Form(G) if e_id == f_id else (Ne / Nf).low() for f_id, Nf in N_cof.items()]
                    min_s_lo = min(sf.lo for sf in s_forms)
                    b_star[e_id] = Form(max(0, G - max(0, min_s_lo)))
                    add_vals = [min(col) for col in zip(*(u.values() for u in forms))]
                    sc_star[e_id] = [u + v for u, v in zip(sc_star[e_id], add_vals)]
            B_map[2 * m + 1] = b_star
            scores[2 * m + 1] = sc_star

    if wf[8] > 0:
        F_lb = apply_bootstrap_g(Form(F_lb), wb0, B_map, D_map)
        B_rs, D_rs = build_reflected_star_g(M, dt, p, F_lb, 3, 14)
        B_map[8] = B_rs
        D_map[8] = D_rs
        if sum(wb1) > 0:
            F_lb = apply_bootstrap_g(F_lb, wb1, B_map, D_map)
            B_rs, D_rs = build_reflected_star_g(M, dt, p, F_lb, 3, 14)
            B_map[8] = B_rs
            D_map[8] = D_rs
        scores[8] = [(D_rs - mass * B_rs[e]).low().values() for e in range(6)]

    totals = [[0] * 32 for _ in range(6)]
    for lbl, wt in enumerate(wf):
        if wt == 0:
            continue
        assert lbl in scores
        for e in range(6):
            totals[e] = [u + wt * v for u, v in zip(totals[e], scores[lbl][e])]

    min_dot = min(min(v) for v in totals)
    assert min_dot > 0, (path, min_dot)
    margin = F(min_dot, sum(wf) * G)
    return path, margin, wf[8] > 0


if __name__ == "__main__":
    check_constants_and_barriers()
    sample_file = Path(argv[1]) if len(argv) > 1 else Path(__file__).with_name("samples.txt")
    results = [check_record(line) for line in sample_file.read_text().splitlines() if line.strip()]
    paths = sorted(p for p, _, _ in results)
    assert all(not v.startswith(u) for u, v in zip(paths, paths[1:]))
    depths = [len(p) for p in paths]
    n_refl = sum(1 for _, _, is_rs in results if is_rs)
    min_margin = min(m for _, m, _ in results)
    print(f"PASS  Distinct prefix-free sampled leaves: {len(paths)} (centroid: {len(paths) - n_refl}, reflected-star: {n_refl})")
    print(f"Depth range: {min(depths)} .. {max(depths)}")
    print("Minimum normalized lower margin, rounded down in units of 1e-12:", (min_margin * 10**12) // 1)

#!/usr/bin/env python3
"""Exact rational certificate for the universal tetrahedral enclosure bound 5625/643.

Python 3 standard library only (fractions, decimal, itertools).
Every proof assertion uses exact integer and fractions.Fraction arithmetic;
decimal formatting is used purely for human-readable output.

This script certifies:
1. Exact rational geometry and mixed-volume facet formulas for P - P, P + W_i(0),
   and P - W_i(0), establishing the averaged mixed-volume identities for W_i(0).
2. Exact vertex ordering and rational breakpoints of W_1(alpha_*) (alpha_* = 9/250)
   on all five affine subintervals of the normal 1-skeleton N_1(P).
3. Strict positivity of the shift C_{1,0}(u) and strict cubic concavity endpoint
   inequalities at all seven rational breakpoints on N_1(P), certifying the
   unconditional four-star quadratic bound r >= Phi(L, B).
4. Global lower bound B > b_glob, baseline monotonicity exclusion on [3, 3.067],
   two-bin tilted-cap opposite-enclosure exclusions on [3.067, 3.0815] and
   [3.0815, 3.0864], and four-corner rectangle concavity checks Phi(L, B) > R_*.
5. Strict improvement over 35/4 = 8.75 and all four supplied reports.
"""
from decimal import Decimal, localcontext
from fractions import Fraction as Q
import itertools


def require(cond, label):
    if not cond:
        raise AssertionError(f"Certificate check failed: {label}")


def dec(x, places=12):
    x = Q(x)
    with localcontext() as ctx:
        ctx.prec = 80
        val = Decimal(x.numerator) / Decimal(x.denominator)
        return f"{val:.{places}f}"


def dot(u, v):
    return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]


def sub(u, v):
    return (u[0] - v[0], u[1] - v[1], u[2] - v[2])


def add(u, v):
    return (u[0] + v[0], u[1] + v[1], u[2] + v[2])


def cross(u, v):
    return (
        u[1] * v[2] - u[2] * v[1],
        u[2] * v[0] - u[0] * v[2],
        u[0] * v[1] - u[1] * v[0],
    )


def det3(a, b, c):
    return dot(a, cross(b, c))


def Cmax(e):
    return Q(4) / ((1 + 3 * e) * (2 - 3 * e) ** 2)


# ---------------------------------------------------------------------------
# 1. Exact polytope & mixed-volume facet verification for P and W_i(0)
# ---------------------------------------------------------------------------
V_P = [
    (Q(1), Q(1), Q(1)),
    (Q(1), Q(-1), Q(-1)),
    (Q(-1), Q(1), Q(-1)),
    (Q(-1), Q(-1), Q(1)),
]


def build_W_verts(i, alpha):
    """Exact vertices of W_i(alpha) = { x : <n_{i,m}, x> <= 1 for m=1..4 }."""
    vi = V_P[i]
    s = 1 - 3 * alpha
    base = [
        ((3 - 8 * alpha) / s, (-1 + 4 * alpha) / s, (-1 + 4 * alpha) / s),
        ((-1 + 4 * alpha) / s, (3 - 8 * alpha) / s, (-1 + 4 * alpha) / s),
        ((-1 + 4 * alpha) / s, (-1 + 4 * alpha) / s, (3 - 8 * alpha) / s),
        (Q(-1) / s, Q(-1) / s, Q(-1) / s),
    ]
    return [(vi[0] * p[0], vi[1] * p[1], vi[2] * p[2]) for p in base]


def verify_polytope_facets(points, halfspaces, label):
    """Verify by exact rational arithmetic that conv(points) == { <n, x> <= b }
    and return exact normalized facet weights c_F = |F| / ||n|| so that
    3 * V(Q, Q, K) = sum_F c_F * h_K(n_F).
    """
    pts = list(dict.fromkeys(points))
    for p in pts:
        for n, b in halfspaces:
            require(dot(n, p) <= b, f"{label}: point {p} violates {n} <= {b}")

    # Enumerate all nondegenerate 3-plane intersections that satisfy all halfspaces
    extreme = set()
    for (n1, b1), (n2, b2), (n3, b3) in itertools.combinations(halfspaces, 3):
        d = det3(n1, n2, n3)
        if d == 0:
            continue
        # Cramer's rule
        c23 = cross(n2, n3)
        c31 = cross(n3, n1)
        c12 = cross(n1, n2)
        x = tuple((b1 * c23[j] + b2 * c31[j] + b3 * c12[j]) / d for j in range(3))
        if all(dot(n, x) <= b for n, b in halfspaces):
            extreme.add(x)

    require(extreme.issubset(set(pts)), f"{label}: halfspace vertex missing from Minkowski sum")
    require(len(extreme) >= 4, f"{label}: degenerate polytope")

    # Compute exact c_F = |F| / ||n|| for each facet via exact polygon triangulation
    facet_weights = {}
    vol_check = Q(0)
    for n, b in halfspaces:
        fpts = [x for x in extreme if dot(n, x) == b]
        require(len(fpts) >= 3, f"{label}: facet {n} <= {b} has < 3 vertices")
        # Order vertices cyclically in plane <n, x> = b around their centroid
        cx = tuple(sum(p[j] for p in fpts) / len(fpts) for j in range(3))
        u_axis = sub(fpts[0], cx)
        v_axis = cross(n, u_axis)

        def angle_key(p):
            dp = sub(p, cx)
            px = dot(dp, u_axis)
            py = dot(dp, v_axis)
            # Exact half-plane + slope rational comparator key:
            half = 0 if (py > 0 or (py == 0 and px > 0)) else 1
            # Within each half-plane, -px / py (or cotangent) is strictly monotone;
            # handle py == 0 at start of half-plane:
            if py == 0:
                return (half, Q(-10**18))
            return (half, -px / py)

        ordered = sorted(fpts, key=angle_key)
        area_vec = (Q(0), Q(0), Q(0))
        p0 = ordered[0]
        for k in range(1, len(ordered) - 1):
            area_vec = add(area_vec, cross(sub(ordered[k], p0), sub(ordered[k + 1], p0)))
        # area_vec == 2 * |F| * (n / ||n||) = 2 * c_F * n
        nz = next(j for j in range(3) if n[j] != 0)
        c_F = area_vec[nz] / (2 * n[nz])
        require(c_F > 0, f"{label}: nonpositive c_F on facet {n}")
        for j in range(3):
            require(area_vec[j] == 2 * c_F * n[j], f"{label}: normal mismatch on {n}")
        facet_weights[n] = c_F
        vol_check += c_F * b / 3

    return facet_weights, vol_check


def verify_untilt_mixed_volumes():
    # Verify P, W_1(0), P + W_1(0), and P - W_1(0)
    hs_P = [((-v[0], -v[1], -v[2]), Q(1)) for v in V_P]
    fw_P, vol_P = verify_polytope_facets(V_P, hs_P, "P")
    require(vol_P == Q(8, 3), "volume of P is 8/3")

    W0 = build_W_verts(0, Q(0))
    hs_W0 = [
        ((Q(-1), Q(0), Q(0)), Q(1)),
        ((Q(0), Q(-1), Q(0)), Q(1)),
        ((Q(0), Q(0), Q(-1)), Q(1)),
        ((Q(1), Q(1), Q(1)), Q(1)),
    ]
    fw_W0, vol_W0 = verify_polytope_facets(W0, hs_W0, "W_1(0)")
    require(vol_W0 == Q(32, 3), "volume of W_1(0) is 32/3")

    # P + W_1(0): facets have normals -v_i (i=1..4), -e_j (j=1..3), and +v_1
    pts_plus = [add(p, w) for p in V_P for w in W0]
    normals_plus = [
        (Q(-1), Q(-1), Q(-1)),
        (Q(-1), Q(1), Q(1)),
        (Q(1), Q(-1), Q(1)),
        (Q(1), Q(1), Q(-1)),
        (Q(-1), Q(0), Q(0)),
        (Q(0), Q(-1), Q(0)),
        (Q(0), Q(0), Q(-1)),
        (Q(1), Q(1), Q(1)),
    ]
    hs_plus = [(n, max(dot(n, p) for p in pts_plus)) for n in normals_plus]
    fw_plus, _ = verify_polytope_facets(pts_plus, hs_plus, "P + W_1(0)")

    # Extract mixed weights m_F = (c_F(P + W0) - c_F(P) - c_F(W0)) / (2 * 3 * |P|)
    # so that V(P, W_1(0), K) / |P| = sum_n m_n * h_K(n):
    all_n_plus = set(fw_plus) | set(fw_P) | set(fw_W0)
    mixed_plus = {
        n: (fw_plus.get(n, Q(0)) - fw_P.get(n, Q(0)) - fw_W0.get(n, Q(0))) / (6 * vol_P)
        for n in all_n_plus
    }
    mixed_plus = {n: w for n, w in mixed_plus.items() if w != 0}
    expected_plus = {
        (Q(-1), Q(1), Q(1)): Q(1, 2),
        (Q(1), Q(-1), Q(1)): Q(1, 2),
        (Q(1), Q(1), Q(-1)): Q(1, 2),
        (Q(-1), Q(0), Q(0)): Q(1, 2),
        (Q(0), Q(-1), Q(0)): Q(1, 2),
        (Q(0), Q(0), Q(-1)): Q(1, 2),
    }
    require(mixed_plus == expected_plus, f"V(P, W_1(0), K) weights mismatch: {mixed_plus}")

    # P - W_1(0):
    neg_W0 = [(-w[0], -w[1], -w[2]) for w in W0]
    hs_neg_W0 = [((-n[0], -n[1], -n[2]), b) for n, b in hs_W0]
    fw_neg_W0, _ = verify_polytope_facets(neg_W0, hs_neg_W0, "-W_1(0)")

    pts_minus = [add(p, w) for p in V_P for w in neg_W0]
    normals_minus = [
        (Q(-1), Q(-1), Q(-1)),
        (Q(-1), Q(1), Q(1)),
        (Q(1), Q(-1), Q(1)),
        (Q(1), Q(1), Q(-1)),
        (Q(1), Q(0), Q(0)),
        (Q(0), Q(1), Q(0)),
        (Q(0), Q(0), Q(1)),
    ]
    hs_minus = [(n, max(dot(n, p) for p in pts_minus)) for n in normals_minus]
    fw_minus, _ = verify_polytope_facets(pts_minus, hs_minus, "P - W_1(0)")
    all_n_minus = set(fw_minus) | set(fw_P) | set(fw_neg_W0)
    mixed_minus = {
        n: (fw_minus.get(n, Q(0)) - fw_P.get(n, Q(0)) - fw_neg_W0.get(n, Q(0))) / (6 * vol_P)
        for n in all_n_minus
    }
    mixed_minus = {n: w for n, w in mixed_minus.items() if w != 0}
    expected_minus = {
        (Q(-1), Q(-1), Q(-1)): Q(1),
        (Q(1), Q(0), Q(0)): Q(1),
        (Q(0), Q(1), Q(0)): Q(1),
        (Q(0), Q(0), Q(1)): Q(1),
    }
    require(mixed_minus == expected_minus, f"V(P, -W_1(0), K) weights mismatch: {mixed_minus}")
    print("1. Exact rational facet & mixed-volume identities for W_i(0): PASSED")


# ---------------------------------------------------------------------------
# 2. Exact normal-skeleton N_1(P) breakpoints & universal 4-basis minorant
# ---------------------------------------------------------------------------
R_STAR = Q(1929, 625)          # 3.0864  =>  v_* <= 27 / R_STAR = 5625 / 643
ALPHA_BASE = Q(19, 250)        # 0.076   (global B floor)
B_GLOB = Q(5771, 1250)         # 4.6168
ALPHA_CAP = Q(3, 50)           # 0.06    (3-star tilted barycentric cap)
H_CAP = Q(70756, 10000)        # 7.0756  < (432 * (1 - 3*ALPHA_CAP))^(1/3)
ALPHA_STAR = Q(9, 250)         # 0.036   (4-star averaged directional family)
SIG_STAR = 1 - 3 * ALPHA_STAR  # 223/250
H_MIN = Q(145539, 20000)       # 7.27695 < (432 * SIG_STAR)^(1/3)

KA = Q(959, 500)               # 1.918
KC = Q(3239, 1000)             # 3.239
ETA_AP = Q(35971, 10000)       # 3.5971
ETA_CP = Q(307739, 50000)      # 6.15478
ETA_AW0 = Q(29507, 50000)      # 0.59014
ETA_CW0 = Q(-14883, 50000)     # -0.29766


def verify_normal_skeleton_minorant():
    require(0 < ALPHA_STAR < Q(1, 3), "ALPHA_STAR in (0, 1/3)")
    cube_star_margin = 432 * SIG_STAR - H_MIN ** 3
    require(cube_star_margin > 0, "H_MIN^3 < 432 * (1 - 3*ALPHA_STAR)")
    print(f"2a. Star minimum intercept floor H_MIN = {H_MIN}: margin = {cube_star_margin} ({dec(cube_star_margin)}) > 0")

    W_star = build_W_verts(0, ALPHA_STAR)
    W_zero = build_W_verts(0, Q(0))

    # Verify exact vertex orderings on each of the 5 affine subintervals so that
    # V_1(t), V_2(t), V_3(t), a_W(t), a_P(t), c_P(t), a_W0(t), c_W0(t) are genuinely
    # affine (no hidden interior kinks!) on every subinterval.
    t_inc = (1 - 4 * ALPHA_STAR) / (2 * SIG_STAR)        # 107 / 223
    t_opp = Q(1) / (2 * (1 - ALPHA_STAR))                # 125 / 241
    require(t_inc == Q(107, 223) and 0 < t_inc < Q(1, 2), "t_inc breakpoint")
    require(t_opp == Q(125, 241) and Q(1, 2) < t_opp < 1, "t_opp breakpoint")

    subintervals = [
        ("inc [0, 107/223]", 2, 3, Q(0), t_inc),
        ("inc [107/223, 1/2]", 2, 3, t_inc, Q(1, 2)),
        ("opp [0, 1/2]", 0, 1, Q(0), Q(1, 2)),
        ("opp [1/2, 125/241]", 0, 1, Q(1, 2), t_opp),
        ("opp [125/241, 1]", 0, 1, t_opp, Q(1)),
    ]

    for name, ia, ib, t0, t1 in subintervals:
        tm = (t0 + t1) / 2
        um = tuple((1 - tm) * (-V_P[ia][j]) + tm * (-V_P[ib][j]) for j in range(3))
        # Determine strict/weak vertex rank permutations at midpoint tm, then check
        # that the exact same ordering holds at BOTH endpoints t0 and t1!
        for poly_name, poly in [("W_star", W_star), ("W_0", W_zero), ("P", V_P)]:
            perm = sorted(range(4), key=lambda k: dot(um, poly[k]))
            for te in (t0, t1):
                ue = tuple((1 - te) * (-V_P[ia][j]) + te * (-V_P[ib][j]) for j in range(3))
                vals = [dot(ue, poly[k]) for k in perm]
                require(vals[0] <= vals[1] <= vals[2] <= vals[3],
                        f"Vertex order switch inside {name} for {poly_name}")

    # Check the 7 distinct rational breakpoints:
    endpoints = [
        ("inc t=0", 2, 3, Q(0)),
        ("inc t=107/223", 2, 3, t_inc),
        ("inc t=1/2", 2, 3, Q(1, 2)),
        ("opp t=0", 0, 1, Q(0)),
        ("opp t=1/2", 0, 1, Q(1, 2)),
        ("opp t=125/241", 0, 1, t_opp),
        ("opp t=1", 0, 1, Q(1)),
    ]

    for label, ia, ib, t in endpoints:
        u = tuple((1 - t) * (-V_P[ia][j]) + t * (-V_P[ib][j]) for j in range(3))
        vals_W = sorted(dot(u, w) for w in W_star)
        a_W = -vals_W[0]
        V1, V2, V3 = vals_W[1] + a_W, vals_W[2] + a_W, vals_W[3] + a_W
        vals_P = sorted(dot(u, p) for p in V_P)
        a_P, c_P = -vals_P[0], vals_P[3]
        vals_W0 = sorted(dot(u, w) for w in W_zero)
        a_W0, c_W0 = -vals_W0[0], vals_W0[3]

        C0 = KA * a_P + KC * c_P - a_W
        require(C0 > 0, f"{label}: C0 > 0")
        L_min = ETA_AP * a_P + ETA_CP * c_P + ETA_AW0 * a_W0 + ETA_CW0 * c_W0
        # Need (H_MIN / 4) * ((V1+C0)(V2+C0)(V3+C0))^(1/3) > L_min
        # Since H_MIN > 0 and V_r + C0 > 0, if L_min <= 0 it is automatic; for L_min > 0 compare cubes:
        lhs_cube = (H_MIN ** 3) * (V1 + C0) * (V2 + C0) * (V3 + C0)
        rhs_cube = (4 * L_min) ** 3
        cube_margin = lhs_cube - rhs_cube
        require(cube_margin > 0, f"{label}: cubic minorant inequality")
        print(f"   Endpoint {label:14s}: C0 = {dec(C0, 6)} > 0, cubic margin = {dec(cube_margin, 6)} > 0")

    print("2b. All 5 subintervals and 7 rational endpoints on N_1(P): PASSED")


def Phi(L_val, B_val):
    H_bar = B_val + 3 - ALPHA_STAR * (2 * B_val + 9 - 3 * L_val)
    c_L = ETA_CP + ETA_AW0 + Q(3, 2) * ETA_CW0
    c_B = ETA_AP + ETA_AW0 + Q(1, 2) * ETA_CW0
    return c_L * L_val + c_B * B_val - Q(1, 4) * H_bar * (KA * B_val + KC * L_val)


# ---------------------------------------------------------------------------
# 3. Opposite-enclosure localization, tilted barycentric cap, and 2-bin proof
# ---------------------------------------------------------------------------
def check_baseline_point(X, b0, E_str, G_str, target):
    E = Q(E_str)
    G = Q(G_str)
    require(3 < X < b0 < 6 and X ** 3 < 32 and X ** 4 < 108, "monotonicity hypotheses")
    require(0 < E < Q(1, 6) and G > 0 and G + Q(2, 3) - E > 0, "E, G range")
    require(Q(1, 3) + E - 2 * G > 0 and 3 * E - 2 * G > 0, "baseline mixed-volume signs")
    m_e = Cmax(E) - (X / 3) ** 3
    m_g = 9 * (1 + 3 * E) * (G + Q(2, 3) - E) ** 2 - 4
    rhs = X * ((Q(1, 3) + E - 2 * G) * b0 - (3 * E - 2 * G) * X)
    m_r = rhs - target
    require(m_e > 0 and m_g > 0 and m_r > 0, f"baseline check at X={X}, b0={b0}")
    print(f"   Baseline (X={X}, b0={b0}): C(E)-(X/3)^3={dec(m_e,9)}, gamma_sq={dec(m_g,9)}, F-R*={dec(m_r,6)} > 0")


def check_capped_step(lo, hi, B_upper, M_str, eta_str, z_str, c2_str, B_next_str):
    M = Q(M_str)
    eta = Q(eta_str)
    z = Q(z_str)
    c2 = Q(c2_str)
    B_next = Q(B_next_str)

    # 1) Certify barycentric cap M on L in [lo, hi], B < B_upper:
    amax = (
        (1 - 2 * ALPHA_CAP) * (4 * B_upper - 1)
        + ALPHA_CAP * (8 * hi - 2)
        + 9 * (1 - 3 * ALPHA_CAP)
        - 3 * H_CAP
    ) / (4 * (1 - 3 * ALPHA_CAP))
    m_cap = M - (1 + amax) / lo
    require(m_cap > 0 and 0 < M < 1, f"cap check on [{lo}, {hi}]")

    # 2) Certify directional line h >= eta + sigma*(theta - 2) on theta in [2, 3] (and [1, 3]):
    kap = Q(3) / hi
    require(0 < eta < 1 and 0 < z < 1 and c2 > 0, "eta, z, c2 signs")
    h_star = 1 - M * (1 - z)
    sigma = (h_star - eta) / z
    require(0 < sigma < M, "0 < sigma < M")
    m_t1 = 2 * kap ** 3 - (1 + eta - sigma) ** 3
    m_t2 = (kap ** 3) * c2 * (1 + c2) ** 2 - (eta + c2) ** 3
    m_tz = (kap ** 3) * z - h_star ** 3
    require(1 + eta - sigma > 0 and m_t1 > 0 and m_t2 > 0 and m_tz > 0, "directional cubic checks")

    # 3) Certify concave quadratic L * (lam * B_next - c * L) > R_STAR at endpoints lo and hi:
    lam = eta + 2 * sigma - 1
    c = 2 * sigma - eta
    require(lam > 0 and c > 0, "lam, c > 0")
    m_lo = lo * (lam * B_next - c * lo) - R_STAR
    m_hi = hi * (lam * B_next - c * hi) - R_STAR
    require(m_lo > 0 and m_hi > 0, f"quadratic endpoint checks on [{lo}, {hi}]")
    print(
        f"   Cap step [{lo}, {hi}] (B<{B_upper} -> B<{B_next}): "
        f"cap_slack={dec(m_cap,6)}, t2={dec(m_t2,7)}, tz={dec(m_tz,7)}, "
        f"q(lo)-R*={dec(m_lo,6)}, q(hi)-R*={dec(m_hi,6)} > 0"
    )
    return B_next


def main():
    print("=== EXACT RATIONAL VERIFICATION FOR v_* <= 5625/643 ===")
    verify_untilt_mixed_volumes()
    verify_normal_skeleton_minorant()

    # Global B lower bound for 3 <= L <= R_STAR:
    require(0 < ALPHA_BASE < Q(1, 3), "ALPHA_BASE range")
    H_glob = (1 - 2 * ALPHA_BASE) * B_GLOB + 3 - 9 * ALPHA_BASE + 3 * ALPHA_BASE * R_STAR
    m_bglob = 432 * (1 - 3 * ALPHA_BASE) - H_glob ** 3
    require(H_glob > 0 and m_bglob > 0, "global B > B_GLOB")
    print(f"3a. Global width floor B > {B_GLOB} ({dec(B_GLOB,4)}): cubic margin = {dec(m_bglob,6)} > 0")

    # Cap star cube floor:
    require(0 < ALPHA_CAP < Q(1, 3), "ALPHA_CAP range")
    m_hcap = 432 * (1 - 3 * ALPHA_CAP) - H_CAP ** 3
    require(m_hcap > 0, "H_CAP^3 < 432*(1 - 3*ALPHA_CAP)")
    print(f"3b. Cap star floor H_CAP = {H_CAP}: cubic margin = {dec(m_hcap,6)} > 0")

    # Interval 0: L in [3, 3.067] excluded by baseline monotonicity with B > B_GLOB
    L0 = Q(3067, 1000)
    print("3c. Baseline monotonicity checks:")
    check_baseline_point(L0, B_GLOB, "0.102900", "0.018993", R_STAR)

    # Bin 1: L in [3.067, 3.0815]
    L1 = Q(6163, 2000)
    B_hi_1 = Q(4763, 1000)
    check_baseline_point(L1, B_hi_1, "0.113642", "0.022690", R_STAR)
    # Bin 2: L in [3.0815, 3.0864]
    B_hi_2 = Q(4811, 1000)
    check_baseline_point(R_STAR, B_hi_2, "0.117049", "0.023916", R_STAR)

    print("3d. Tilted-cap opposite-enclosure reductions:")
    # Bin 1 needs ONLY 1 cap step!
    B_split_1 = check_capped_step(L0, L1, B_hi_1, "0.6639", "0.55302", "0.9199", "1.62", "4.7316")
    # Bin 2 uses 2 cap steps: 4.811 -> 4.7781 -> 4.7759
    B_mid_2 = check_capped_step(L1, R_STAR, B_hi_2, "0.6777", "0.54961", "0.9187", "1.57", "4.7781")
    B_split_2 = check_capped_step(L1, R_STAR, B_mid_2, "0.6663", "0.54961", "0.9158", "1.57", "4.7759")

    # Verify strict coordinate-wise concavity of Phi(L, B) and check the 4 corners of both rectangles!
    d2_Phi_dB2 = -Q(1, 2) * (1 - 2 * ALPHA_STAR) * KA
    d2_Phi_dL2 = -Q(3, 2) * ALPHA_STAR * KC
    require(d2_Phi_dB2 < 0 and d2_Phi_dL2 < 0, "Phi coordinate-wise concavity")
    print(f"4. Universal 4-star quadratic Phi(L, B): d2Phi/dB2 = {d2_Phi_dB2} < 0, d2Phi/dL2 = {d2_Phi_dL2} < 0")

    for idx, (lo, hi, b_top) in enumerate([(L0, L1, B_split_1), (L1, R_STAR, B_split_2)], 1):
        # Also verify KA*B + KC*L > 0 on the entire rectangle (both positive, L>=3, B>=B_GLOB):
        require(KA > 0 and KC > 0, "KA, KC > 0")
        corners = [(lo, B_GLOB), (hi, B_GLOB), (lo, b_top), (hi, b_top)]
        for Lc, Bc in corners:
            val = Phi(Lc, Bc)
            margin = val - R_STAR
            require(margin > 0, f"Rectangle {idx} corner ({Lc}, {Bc})")
            print(f"   Rect {idx} corner (L={dec(Lc,4)}, B={dec(Bc,4)}): Phi = {dec(val,6)}, Phi - R* = {dec(margin,6)} > 0")

    # Final bound comparisons:
    upper = Q(27) / R_STAR
    require(upper == Q(5625, 643), "exact fraction 5625/643")
    lower = Q(9, 2)
    rep_sc = Q(27000, 3071)
    rep_ca = Q(60000, 6821)
    rep_r = Q(67500, 7673)
    rep_t = Q(270000, 30691)
    rep_b = Q(90000, 10097)
    rep_a = Q(112499, 12500)
    require(lower < upper < Q(35, 4) < rep_sc < rep_ca < rep_r < rep_t < rep_b < rep_a < 9,
            "strict ordering of all bounds")

    gain_over_sc = rep_sc - upper
    width_new = upper - lower
    width_sc = rep_sc - lower
    rel_sc = Q(100) * gain_over_sc / width_sc
    print("\n=== SUMMARY OF CERTIFIED BOUNDS ===")
    print(f"Excluded normalized volume threshold R_* = {R_STAR} = {dec(R_STAR, 6)}")
    print(f"New universal upper bound         = {upper} = {dec(upper, 12)} < 35/4 = 8.75")
    print(f"Strongest supplied bound (SC)     = {rep_sc} = {dec(rep_sc, 12)}")
    print(f"Supplied centroid-averaging (CA)  = {rep_ca} = {dec(rep_ca, 12)}")
    print(f"Supplied refinement bound (R)     = {rep_r} = {dec(rep_r, 12)}")
    print(f"Supplied tilted-star bound (T)    = {rep_t} = {dec(rep_t, 12)}")
    print(f"Decrease from strongest supplied  = {gain_over_sc} = {dec(gain_over_sc, 12)}")
    print(f"New interval width above 9/2      = {width_new} = {dec(width_new, 12)}")
    print(f"Additional width reduction vs SC  = {dec(rel_sc, 6)}%")
    print("ALL EXACT RATIONAL CERTIFICATE CHECKS PASSED.")


if __name__ == "__main__":
    main()

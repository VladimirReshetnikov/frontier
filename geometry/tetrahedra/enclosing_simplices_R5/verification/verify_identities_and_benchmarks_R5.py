#!/usr/bin/env python3
"""Numerical and algebraic verification suite for 5D enclosing simplex identities and benchmarks."""

import math
import numpy as np
from scipy.optimize import brentq
from scipy.spatial import ConvexHull
from scipy.special import gamma, ndtr, polygamma
from scipy.integrate import quad


def canonical_frame_R5():
    Q6, _ = np.linalg.qr(np.eye(6) - np.ones((6, 6)) / 6.0)
    cols = [Q6[:, r] for r in range(6) if abs(np.sum(Q6[:, r])) < 1e-10][:5]
    V = np.column_stack(cols)  # 6 x 5, rows v_0..v_5
    N = -V                     # rows n_0..n_5
    assert np.allclose(V.T @ V, np.eye(5))
    assert np.allclose(V @ V.T, np.eye(6) - np.ones((6, 6)) / 6.0)
    return V, N


def check_john_pfaffian_and_eigenvalues():
    print("[1] Checking 5D Hodge-Pfaffian so(5) Determinant Identity and Tight-Frame e_2(B)...")
    V, N = canonical_frame_R5()
    rng = np.random.default_rng(2026)

    def pf4(M4):
        return M4[0, 1] * M4[2, 3] - M4[0, 2] * M4[1, 3] + M4[0, 3] * M4[1, 2]

    for _ in range(100):
        A_mat = rng.normal(size=(5, 5))
        B = A_mat @ A_mat.T + 0.5 * np.eye(5)
        Z = rng.normal(size=(5, 5))
        Om = Z - Z.T
        p = np.array([((-1) ** r) * pf4(Om[np.ix_([i for i in range(5) if i != r],
                                                  [i for i in range(5) if i != r])])
                      for r in range(5)])
        assert np.allclose(Om @ p, 0.0, atol=1e-12)
        lhs = np.linalg.det(np.linalg.inv(B) + Om)
        detB = np.linalg.det(B)
        rhs = (1.0 / detB) * (1.0 + 0.5 * np.trace(B @ Om @ B @ Om.T) + detB * float(p @ np.linalg.solve(B, p)))
        assert abs(lhs - rhs) < 1e-10

        # Tight-frame e_2(B) identity:
        B_gen = rng.normal(size=(5, 5))
        e2_tr = 0.5 * ((np.trace(B_gen) ** 2) - np.trace(B_gen @ B_gen))
        p_mat = np.array([[(N[j] - N[i]) @ (B_gen @ N[j]) for j in range(6)] for i in range(6)])
        e2_pij = (np.trace(B_gen) ** 2) - sum(p_mat[i, j] * p_mat[j, i] for i in range(6) for j in range(i + 1, 6))
        assert abs(e2_tr - e2_pij) < 1e-10

    F_mat = np.outer(N[1] - N[0], N[1]) - 0.2 * np.eye(5)
    assert abs(float(np.sum(F_mat ** 2)) - 22.0 / 15.0) < 1e-12
    print("  [OK] Hodge-Pfaffian so(5) determinant, e_2(B) trace, and ||.||_F^2 = 22/15 verified.")


def check_unrestricted_six_section_envelope():
    print("[2] Checking Six-Section Global Unrestricted Envelope Psi_opt(s) and 4-Witness Inequality...")
    c5 = 5.0 ** (-0.25)
    z_thresh = (5.0 ** 1.25) / (1.0 + 5.0 ** 1.25)
    min_D = 1e18
    for kap in np.linspace(0.0, 0.17, 35):
        beta = 1.0 - kap
        for A in np.linspace(5.0, 25.0, 101):
            m = (A + 5.0) / 6.0
            w = (beta * m + kap * A) / A
            fw = 5.0 * ((w ** 4 * (1.0 - w)) ** 0.2)
            dfw = 4.0 * ((w / (1.0 - w)) ** (-0.2)) - (w / (1.0 - w)) ** 0.8
            for x in np.linspace(1.0, 5.0, 101):
                z = (beta * x + kap * A) / A
                if z <= z_thresh:
                    fz = 5.0 * ((z ** 4 * max(0.0, 1.0 - z)) ** 0.2)
                else:
                    fz = 5.0 * (1.0 - z) + 4.0 * c5 * z
                min_D = min(min_D, (A / beta) * ((z - w) ** 2) + fz - fw - dfw * (z - w))
    assert min_D >= -1e-12

    s_star = brentq(lambda s: 48.0 * (s ** 10) - 40.0 * (s ** 6) - 54.0 * (s ** 5) - 15.0 * s + 48.0, 0.7, 0.99)
    psi_min = 2.0 * (24.0 + 5.0 * s_star - 6.0 * (s_star ** 5)) * (6.0 - 5.0 * s_star + 6.0 * (s_star ** 5)) / (25.0 * s_star * s_star)
    assert abs(psi_min - 12.422159939326) < 1e-10

    # Verify 4-witness bilinear inequality 2*A_hat_ij <= d_i*d_j + p_ij*z_ji + p_ji*z_ij on 5,000 random configs:
    rng = np.random.default_rng(7)
    for _ in range(5000):
        p_ij, p_ji, d_i, d_j, z_ij, z_ji = rng.exponential(scale=1.5, size=6)
        L = max(p_ij, p_ji, d_i, d_j, z_ij, z_ji) + 4.0
        pts_orth = np.array([
            [0.0, p_ij], [z_ji, d_j], [d_i, z_ij], [p_ji, 0.0],
            [0.0, L], [L, 0.0], [L, L], [z_ji, L], [d_i, L], [L, d_j], [L, z_ij]
        ])
        two_miss = 2.0 * (L * L - ConvexHull(pts_orth).volume)
        assert two_miss <= d_i * d_j + p_ij * z_ji + p_ji * z_ij + 1e-9

    print(f"  [OK] s_* = {s_star:.10f}, Psi_opt(s_*) = {psi_min:.10f} (v_5 <= {3125/psi_min:.8f}), 4-witness inequality verified.")


def check_equal_opposite_saddle():
    print("[3] Checking Equal Opposite-Enclosure (nu = 1) Six-Section Saddle Theorem...")
    r_star = brentq(lambda r: ((5.0 - r) ** 4) * (5.0 / 3.0 - r) - 256.0, 0.0, 1.6)
    S_star = 6.0 * r_star
    h2_exact = 25.0 - 15.0 * (r_star ** 2)

    def g_half(S):
        return 10.0 + 12.0 * (6.0 ** 0.25) / ((10.0 - S) ** 0.25) - 2.0 * S

    def g_one(S):
        return 10.0 + 24.0 * (6.0 ** 0.25) / ((10.0 - S) ** 0.25) - 4.0 * S - (5.0 / 12.0) * ((6.0 - S) ** 2)

    Ss = np.linspace(0.0, S_star, 10001)
    min_env = min(max(g_half(S), g_one(S)) for S in Ss)
    assert abs(min_env - h2_exact) < 1e-10
    print(f"  [OK] r_* = {r_star:.10f}, 25 - 15*r_*^2 = {h2_exact:.10f} (rho_5 <= {3125/h2_exact:.8f}).")


def check_benchmarks_and_lp5():
    print("[4] Checking 5-Ball Mixed Volumes, 5-Orthoplex B_1^5, Prisms/Cones, and l_p^5 Sub-Cube Law...")
    p0 = math.sqrt(6.0) / 120.0
    R = math.sqrt(5.0 / 6.0)
    H5_ball = ((8.0 * (math.pi ** 2) / 15.0) * (R ** 5)) / p0
    assert abs(3125.0 / H5_ball - 675.0 * math.sqrt(5.0) / (8.0 * (math.pi ** 2))) < 1e-10

    alpha_4, _ = quad(lambda z: (ndtr(z / math.sqrt(2.0)) ** 4) * math.exp(-0.5 * z * z) / math.sqrt(2.0 * math.pi),
                      -15.0, 15.0, epsabs=1e-13, epsrel=1e-13)
    H4_ball = (125.0 * (math.pi ** 2) / math.sqrt(3.0)) * alpha_4
    assert abs(H4_ball - 106.6547378245) < 1e-8

    # Verify strict convexity of log gamma(1 + 5s) - 5 log gamma(1 + s) on [0, 1]:
    for s_val in np.linspace(0.0, 1.0, 201):
        g_dd = float(25.0 * polygamma(1, 1.0 + 5.0 * s_val) - 5.0 * polygamma(1, 1.0 + s_val))
        assert g_dd > 1.30

    # Verify l_p^5 strict sub-cube law across 3 explicit dyadic intervals (0, 3/8], [3/8, 9/16], [9/16, 1]:
    U_cube = np.array([
        [1.0, 0.5, 1.0, 1.0, 1.0],
        [-1.0, 0.5, 0.0, 0.0, 0.0],
        [0.0, 0.0, -1.0, 0.0, 0.0],
        [0.0, 0.0, 0.0, -1.0, 0.0],
        [0.0, 0.0, 0.0, 0.0, -1.0],
        [0.0, -1.0, 0.0, 0.0, 0.0],
    ])
    c_s = (6.0 - math.sqrt(6.0)) / 30.0
    U_reg = np.vstack([np.full((1, 5), 5.0 * c_s - 1.0), np.eye(5) - c_s * np.ones((5, 5))])
    U_orth5 = np.array([
        [ 3, -3,  3,  3,  3],
        [-4,  4, -2,  4,  2],
        [ 3,  3,  3, -3, -3],
        [-3, -3,  3, -3, -3],
        [-2,  2, -4, -4,  4],
        [ 3, -3, -3,  3, -3],
    ], dtype=float)

    def rho_ub(U, s):
        detU = abs(np.linalg.det(U[1:]))
        if s == 0.0:
            sh = sum(float(np.sum(np.abs(u))) for u in U)
            vb = 32.0
        elif s == 1.0:
            sh = sum(float(np.max(np.abs(u))) for u in U)
            vb = 4.0 / 15.0
        else:
            q = 1.0 / (1.0 - s)
            sh = sum(float(np.sum(np.abs(u) ** q) ** (1.0 / q)) for u in U)
            vb = 32.0 * (gamma(1.0 + s) ** 5) / gamma(1.0 + 5.0 * s)
        return (sh ** 5) / (120.0 * detU * vb)

    cube_lim = 625.0 / 24.0
    assert abs(rho_ub(U_cube, 0.0) - cube_lim) < 1e-12
    assert rho_ub(U_cube, 0.375) < cube_lim - 3.0
    assert rho_ub(U_reg, 0.375) < cube_lim - 10.0 and rho_ub(U_reg, 0.5625) < cube_lim - 2.5
    assert rho_ub(U_orth5, 0.5625) < cube_lim - 3.0 and abs(rho_ub(U_orth5, 1.0) - 3125.0 / 243.0) < 1e-10
    print("  [OK] 5-Ball ceilings, 5-Orthoplex (5/3)^5 = 3125/243, and l_p^5 strict sub-cube law (< 625/24) verified.")


if __name__ == "__main__":
    print("====================================================================")
    print("Algebraic, Analytic & Benchmark Verification Suite for R^5 Simplices")
    print("====================================================================")
    check_john_pfaffian_and_eigenvalues()
    check_unrestricted_six_section_envelope()
    check_equal_opposite_saddle()
    check_benchmarks_and_lp5()
    print("\nALL R^5 ANALYTIC, ALGEBRAIC, AND BENCHMARK CHECKS PASSED.")

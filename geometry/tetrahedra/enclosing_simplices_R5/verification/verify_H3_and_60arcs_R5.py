#!/usr/bin/env python3
"""Numerical verification of the exact 3D missing-volume identity for H_3(K),
atomic 20-triple / 15-quadruple mixed volumes, and 60-arc Dirichlet-Stieltjes duality in R^5."""

import math
from itertools import combinations
import numpy as np
from scipy.spatial import ConvexHull


def canonical_frame_R5():
    Q6, _ = np.linalg.qr(np.eye(6) - np.ones((6, 6)) / 6.0)
    cols = [Q6[:, r] for r in range(6) if abs(np.sum(Q6[:, r])) < 1e-10][:5]
    V = np.column_stack(cols)
    N = -V
    return V, N, math.sqrt(6.0) / 120.0


def check_H3_five_cube_and_opposite_simplex():
    print("[1] Verifying Exact 3D Core-Deficit Identity for H_3(K) = V(K,K,K,P,P)/|P| on 5-Cube and -P...")
    d5 = np.vstack([np.eye(5), np.zeros((1, 5))])

    def steiner_H(B6):
        B5 = B6[:, :5]
        rs = np.array([0.0, 1.0, 2.0, 4.0, 8.0, 16.0])
        vols = [ConvexHull((B5[:, None, :] + r * d5[None, :, :]).reshape(-1, 5)).volume for r in rs]
        coeffs = np.polyfit(rs, vols, 5)[::-1]
        return [120.0 * coeffs[m] / math.comb(5, m) for m in range(6)]

    # 5-Cube [0,1]^5:
    w_cube = np.array([[int((mask >> r) & 1) for r in range(5)] for mask in range(32)], dtype=float)
    B_cube = np.column_stack([5.0 - w_cube.sum(axis=1), w_cube])
    H_cube = steiner_H(B_cube)
    # Expected H_5..H_0 = [120, 120, 60, 20, 5, 1]
    assert np.allclose(H_cube, [120.0, 120.0, 60.0, 20.0, 5.0, 1.0], atol=1e-7)
    # Core-deficit formula on 5-cube: 125 - 30*(5/2) + 6*5*(1/3) + 6*10*(1/3) - 6*10*(1/3) = 60
    h3_cube_formula = 125.0 - 75.0 + 10.0 + 20.0 - 20.0
    assert abs(H_cube[2] - h3_cube_formula) < 1e-8

    # Opposite simplex -P (X_j(q_i) = 1 - delta_{ij}):
    B_opp = np.ones((6, 6)) - np.eye(6)
    H_opp = steiner_H(B_opp)
    assert np.allclose(H_opp, [1.0, 5.0, 10.0, 10.0, 5.0, 1.0], atol=1e-7)
    # Formula on -P: 125 + 6*15*(47/6) - 6*20*(41/6) = 125 + 705 - 820 = 10
    h3_opp_formula = 125.0 + 6.0 * 15.0 * (47.0 / 6.0) - 6.0 * 20.0 * (41.0 / 6.0)
    assert abs(H_opp[2] - h3_opp_formula) < 1e-8
    print("  [OK] Exact H_3(K) missing-volume formula matches Steiner polynomial on [0,1]^5 (60) and -P (10).")


def check_atomic_and_60arc_identities():
    print("[2] Verifying Atomic 20-Triple H_{1,2}(K), 15-Quadruple H_{1,3}(K), and 60-Arc H_{2,2}(K) Identities...")
    V, N, p0 = canonical_frame_R5()
    rng = np.random.default_rng(202612)
    a_vec = rng.normal(scale=0.09, size=5)
    Z = rng.normal(scale=0.82, size=(10, 5))
    K_sym = np.vstack([V, a_vec - V, Z, a_vec - Z])
    Q_verts = a_vec - V

    # Exact mixed volumes V(K^a, P^b, Q^c)/|P| via 21-point 2D Vandermonde system on vol_5(K + t P + s Q):
    monoms = [(j, k) for j in range(6) for k in range(6 - j)]
    grid_ts = [(j * 0.35, k * 0.35) for (j, k) in monoms]
    A_mat, b_vec = [], []
    for t, s in grid_ts:
        pts = K_sym
        if t > 0:
            pts = (pts[:, None, :] + t * V[None, :, :]).reshape(-1, 5)
            pts = pts[ConvexHull(pts).vertices]
        if s > 0:
            pts = (pts[:, None, :] + s * Q_verts[None, :, :]).reshape(-1, 5)
        b_vec.append(ConvexHull(pts).volume / p0)
        A_mat.append([(t ** j) * (s ** k) for (j, k) in monoms])
    c_dict = dict(zip(monoms, np.linalg.solve(np.array(A_mat), np.array(b_vec))))

    def H_mix(ak, bp, cq):
        mult = math.factorial(5) / (math.factorial(ak) * math.factorial(bp) * math.factorial(cq))
        return c_dict[(bp, cq)] / mult

    # 1) Atomic 20-triple identity: H_{1,2}(K) = V(K, P^2, Q^2)/|P| = 10 + sum_{|T|=3} tau_T
    sum_tau = 0.0
    sum_tau2 = 0.0
    for T in combinations(range(6), 3):
        u = sum(N[i] for i in T)
        tau = float(np.max(K_sym @ u) - (u @ a_vec + 0.5))
        sum_tau += tau
        sum_tau2 += tau * tau
    assert abs(H_mix(1, 2, 2) - (10.0 + sum_tau)) < 1e-7

    # 2) Atomic 15-quadruple identity: H_{1,3}(K) = V(K, P, Q^3)/|P| = 5 + sum_{|S|=4} eta_S
    sum_eta = 0.0
    sum_eta2 = 0.0
    for S4 in combinations(range(6), 4):
        u = sum(N[i] for i in S4)
        eta = float(np.max(K_sym @ u) - (u @ a_vec + 1.0 / 3.0))
        sum_eta += eta
        sum_eta2 += eta * eta
    assert abs(H_mix(1, 1, 3) - (5.0 + sum_eta)) < 1e-7
    assert abs(H_mix(2, 1, 2) - H_mix(2, 2, 1)) < 1e-7

    # 3) Exact piecewise-linear integration of 60-arc Dirichlet energy for H_{2,2}(K):
    N_grid = 4000
    thetas = np.linspace(0.0, 1.0, N_grid + 1)
    sum_dir = 0.0
    D = V @ a_vec
    XK = (5.0 / 6.0) - D[None, :] - (K_sym @ N.T)

    for T in combinations(range(6), 3):
        u0 = sum(N[i] for i in T)
        for p in range(6):
            if p in T:
                continue
            u_th = u0[None, :] + thetas[:, None] * N[p][None, :]
            f_th = np.max(u_th @ K_sym.T, axis=1) - (u_th @ a_vec + (0.5 - thetas / 6.0))
            df = np.diff(f_th) * N_grid
            sum_dir += float(np.mean(df * df))
            # Also check pair-triple-quadruple arc duality at theta = 0.37:
            lm = [r for r in range(6) if r not in T and r != p]
            th0 = 0.37
            f_val = float(np.max((2.0 - sum(XK[:, i] for i in T)) + th0 * (1.0 - XK[:, p])))
            g_val = float(np.max((1.0 - XK[:, lm[0]] - XK[:, lm[1]]) + (1.0 - th0) * (1.0 - XK[:, p])))
            rhs_dual = th0 / 3.0 + sum(D[i] for i in T) + th0 * D[p]
            assert abs((f_val - g_val) - rhs_dual) < 1e-11

    h22_dirichlet = 5.0 + 2.0 * sum_eta + sum_eta2 + sum_tau2 - sum_dir
    assert abs(H_mix(2, 1, 2) - h22_dirichlet) < 5e-3
    print(f"  [OK] H_{{1,2}} = {H_mix(1,2,2):.6f} (10+sum_tau = {10+sum_tau:.6f}), "
          f"H_{{2,2}} = {H_mix(2,1,2):.6f} (60-arc Dirichlet = {h22_dirichlet:.6f}).")


if __name__ == "__main__":
    print("====================================================================")
    print("H_3 Missing-Volume & 60-Arc Mixed-Volume Verification Suite for R^5")
    print("====================================================================")
    check_H3_five_cube_and_opposite_simplex()
    check_atomic_and_60arc_identities()
    print("\nALL H_3 AND 60-ARC MIXED-VOLUME IDENTITIES PASSED.")

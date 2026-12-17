#!/usr/bin/env python3
"""
verify_identities_and_benchmarks.py
Standalone verification suite for all algebraic identities, calculus bounds,
exact prism/cone equalities, 20-gap cyclic 2-star determinants, 30-arc
Popoviciu energy identities, and 4D benchmark convex bodies.
"""

import math
import numpy as np
from scipy.optimize import brentq, minimize
from scipy.spatial import ConvexHull


def check_unrestricted_tangent_theorem():
    print("[1] Checking Global Unrestricted Monomial-Concavity Tangent Theorem (kappa = 1/19 and kappa = 0)...")
    for kappa, label in [(1.0 / 19.0, "kappa=1/19"), (0.0, "kappa=0")]:
        def f_k(A, x):
            u = (1.0 - kappa) * (A - x)
            v = (1.0 - kappa) * x + kappa * A
            t = x if u <= 1e-15 else min(x, (v / u) ** 0.75)
            quad = -kappa * A * A - 2.0 * (1.0 - kappa) * A * x + (1.0 - kappa) * x * x
            return quad + u * t + 3.0 * v * (t ** (-1.0 / 3.0))

        def df_k_m(A):
            m = (A + 4.0) / 5.0
            u = (1.0 - kappa) * (A - m)
            v = (1.0 - kappa) * m + kappa * A
            t = (v / u) ** 0.75
            assert t < m, f"m not in interior branch at A={A}"
            return (1.0 - kappa) * (-2.0 * A + 2.0 * m - t + 3.0 * (t ** (-1.0 / 3.0)))

        def d2f_int(A, x):
            v = (1.0 - kappa) * x + kappa * A
            return 2.0 * (1.0 - kappa) - 0.75 * ((1.0 - kappa) ** 2) * (A * A) / ((v ** 1.25) * ((A - v) ** 1.75))

        min_gap = 1e18
        min_d2m = 1e18
        for A in np.linspace(4.0, 16.0, 241):
            m = (A + 4.0) / 5.0
            fm = f_k(A, m)
            dfm = df_k_m(A)
            min_d2m = min(min_d2m, d2f_int(A, m))
            xs = np.linspace(1.0, 4.0, 401)
            gap = min(f_k(A, x) - (fm + dfm * (x - m)) for x in xs)
            min_gap = min(min_gap, gap)
        psi_4 = 16.0 + 2.5 * f_k(4.0, 1.6)
        psi_45 = 20.25 + 2.5 * f_k(4.5, 1.7)
        assert min_gap >= -1e-12, f"Tangent support violated: {min_gap}"
        assert min_d2m > 0.5, f"Convexity at m failed: {min_d2m}"
        print(f"  [OK] {label}: Psi(4)={psi_4:.10f} (rho<={256/psi_4:.8f}), "
              f"Psi(9/2)={psi_45:.10f} (rho<={256/psi_45:.8f}), min_gap={min_gap:.2e}")


def check_five_section_equal_opposite():
    print("[2] Checking Equal Opposite-Enclosure (nu = 1) Five-Section Saddle Theorem...")
    r_star = brentq(lambda r: 3.0 * ((1.6 - r) ** (-1.0 / 3.0)) + r - 4.0, 0.0, 1.5)
    S_star = 5.0 * r_star
    h2_exact = 16.0 - 10.0 * (r_star ** 2)

    def g_half(S):
        return 6.0 + 7.5 * (5.0 ** (1.0 / 3.0)) / ((8.0 - S) ** (1.0 / 3.0)) - 1.5 * S

    def g_one(S):
        return 6.0 + 15.0 * (5.0 ** (1.0 / 3.0)) / ((8.0 - S) ** (1.0 / 3.0)) - 3.0 * S - 0.4 * ((5.0 - S) ** 2)

    Ss = np.linspace(0.0, S_star, 10001)
    min_env = min(max(g_half(S), g_one(S)) for S in Ss)
    assert abs(min_env - h2_exact) < 1e-10
    print(f"  [OK] r_* = {r_star:.10f}, 16 - 10*r_*^2 = {h2_exact:.10f}, rho_4 <= {256/h2_exact:.10f}")


def check_pentagon_and_popoviciu():
    print("[3] Checking 2D Pentagon Gain, Dual Cost c_{1,1}^{(beta)}, and 30-Arc Quadratic Identity...")
    rng = np.random.default_rng(2026)
    for _ in range(1000):
        s, t = rng.random(2)
        z = rng.random() * (1.0 - s)
        w = rng.random() * (1.0 - t)
        sig = max(z, w) + rng.random() * (1.0 - max(z, w))
        x1, y1 = s, 1.0 - s - z
        x2, y2 = 1.0 - t - w, t
        cands = [0.0, 1.0 - sig] + [xc for xc in (x1, x2, 1.0 - sig - y1, 1.0 - sig - y2) if 0.0 <= xc <= 1.0 - sig]
        ctrue = min(
            1.0 - 2.0 * (4.0 - ConvexHull(np.array([[1, 0], [0, 1], [x1, y1], [x2, y2], [x, 1 - sig - x], [2, 0], [0, 2], [2, 2]])).volume)
            for x in cands
        )
        clb = max(sig, z, w, s * w + t * z + z * w, min(z, w) + max(0.0, s + t - 1.0 + max(z, w)) * sig)
        assert ctrue >= clb - 1e-11

    # Verify 30-arc straight-line identity L_0 numerically on 200 random (sigma, D) configurations:
    edges = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    triples = [(i, j, k) for i in range(5) for j in range(i + 1, 5) for k in range(j + 1, 5)]
    for _ in range(200):
        w = rng.random(10)
        D = list(rng.normal(size=4))
        D.append(-sum(D))
        sig = {}
        u = [0.0] * 5
        for idx, (i, j) in enumerate(edges):
            sig[(i, j)] = sig[(j, i)] = w[idx]
            u[i] += w[idx]
            u[j] += w[idx]
        L0_direct = 4.0
        for i, j, k in triples:
            l, m = [r for r in range(5) if r not in (i, j, k)]
            tau = sig[(l, m)] + 0.2 - D[l] - D[m]
            L0_direct += tau * (2.0 + tau) - ((tau - sig[(i, j)]) ** 2 + (tau - sig[(i, k)]) ** 2 + (tau - sig[(j, k)]) ** 2)
        L0_direct += sum(wi * wi for wi in w)
        S = float(np.sum(w))
        L0_formula = (36.0 / 5.0 + 12.0 / 5.0 * S + 2.0 * S * S
                      - 2.0 * float(np.sum(w * w))
                      - 2.0 * sum(um * um for um in u)
                      - 6.0 * sum(Dm * Dm for Dm in D)
                      + 8.0 * sum(u[m] * D[m] for m in range(5)))
        assert abs(L0_direct - L0_formula) < 1e-11

    # Verify Two-Interval Midpoint-Sag Popoviciu inequality on random convex piecewise-linear functions:
    for _ in range(500):
        N = 40
        a_min, b_max = -1.7, 1.0
        slopes = np.sort(rng.uniform(a_min, b_max, N))
        dt = 1.0 / N
        I = float(np.mean(slopes))
        f_half = 0.5 * float(np.mean(slopes[: N // 2]))
        Delta = 0.5 * I - f_half
        dir_energy = float(np.mean(slopes * slopes))
        bound = I * I + 2.0 * (b_max - a_min) * Delta - 4.0 * Delta * Delta
        assert dir_energy <= bound + 1e-12
    print("  [OK] 2D Pentagon inequality, 30-Arc quadratic identity L_0, and Midpoint-Sag Popoviciu verified.")


def check_cyclic_2star_and_eigenvalues():
    print("[4] Checking 20-Gap Cyclic 2-Star Isotropic Determinant (= 11) and Tight-Frame e_2(B) Identity...")
    # Canonical centroid frame in R^4:
    # Build 5 zero-sum vectors v_0..v_4 with sum v_i v_i^T = I_4 and v_i^T v_j = delta_ij - 1/5:
    H5 = np.ones((5, 5)) / np.sqrt(5.0)
    Q, _ = np.linalg.qr(np.eye(5) - np.ones((5, 5)) / 5.0)
    # Pick 4 orthonormal columns orthogonal to ones:
    cols = [Q[:, k] for k in range(5) if abs(np.sum(Q[:, k])) < 1e-10][:4]
    V = np.column_stack(cols)  # 5 x 4, V^T V = I_4, V V^T = I_5 - J_5/5
    N_mat = -V
    det_base = abs(np.linalg.det(N_mat[1:]))  # = sqrt(5)/5^... wait: det(N[1:] N[1:]^T) = det(I_4 - J_4/5) = 1/5 => det_base = 1/sqrt(5)
    # Cyclic 2-stars at isotropic G_ij = 1: u_r = (n_{r+1} + n_r) + (n_{r+2} + n_r) = 2*n_r + n_{r+1} + n_{r+2}?
    # Wait: W_{i,j} = n_j + G_{ij}^{-1} n_i! For out-star from r to r+1, r+2:
    # W_{r, r+1} + W_{r, r+2} = (n_{r+1} + n_r) + (n_{r+2} + n_r) = 2*n_r + n_{r+1} + n_{r+2}.
    # Wait: sum_{r=0}^4 (2*n_r + n_{r+1} + n_{r+2}) = 4 * sum n_r = 0!
    # Check relative determinant |det(u_1..u_4)| / det_base:
    U_star = np.array([2.0 * N_mat[r] + N_mat[(r + 1) % 5] + N_mat[(r + 2) % 5] for r in range(5)])
    rel_det = abs(np.linalg.det(U_star[1:])) / det_base
    assert abs(rel_det - 11.0) < 1e-10, f"Expected 11, got {rel_det}"

    # Check tight-frame Cauchy-Binet identity for e_2(B) on random 4x4 matrices B:
    rng = np.random.default_rng(77)
    for _ in range(100):
        B = rng.normal(size=(4, 4))
        eigs = np.linalg.eigvals(B)
        e2_eig = float(np.real(sum(eigs[a] * eigs[b] for a in range(4) for b in range(a + 1, 4))))
        e2_tr = 0.5 * ((np.trace(B) ** 2) - np.trace(B @ B))
        p = np.zeros((5, 5))
        for i in range(5):
            for j in range(5):
                p[i, j] = float((N_mat[j] - N_mat[i]) @ (B @ N_mat[j]))
        e2_pij = (np.trace(B) ** 2) - sum(p[i, j] * p[j, i] for i in range(5) for j in range(i + 1, 5))
        assert abs(e2_eig - e2_tr) < 1e-10 and abs(e2_tr - e2_pij) < 1e-10
    print(f"  [OK] Cyclic 2-star relative determinant = {rel_det:.1f} (4*11^(1/4) = {4*11**0.25:.6f}), e_2(B) identity verified.")


def check_exact_prism_and_cone_equalities():
    print("[5] Numerically cross-checking Exact All-Dimension Prism and Cone Equalities in R^4...")
    # Simplicial prism Delta_3 x [0,1]: |Delta_3 x [0,1]| = 1/6, exact rho_4 = 64/27 = 2.37037037...
    verts_prism = np.array([
        [0, 0, 0, 0], [1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0],
        [0, 0, 0, 1], [1, 0, 0, 1], [0, 1, 0, 1], [0, 0, 1, 1]
    ], dtype=float)
    vol_prism = 1.0 / 6.0

    # Pyramid Cone([0,1]^3) with apex (0,0,0,1): |Cone| = 1/4, exact rho_4 = rho_3([0,1]^3) = 9/2 = 4.5
    verts_cone = np.array([
        [x, y, z, 0.0] for x in (0, 1) for y in (0, 1) for z in (0, 1)
    ] + [[0.0, 0.0, 0.0, 1.0]], dtype=float)
    vol_cone = 0.25

    def min_simplex_ratio(verts, vol_body, n_starts=20):
        rng = np.random.default_rng(123)
        best = 1e18
        for _ in range(n_starts):
            x0 = rng.normal(size=16)
            def obj(x):
                U = x.reshape(4, 4)
                d = abs(np.linalg.det(U))
                if d < 1e-7:
                    return 1e12
                all_U = np.vstack([-U.sum(axis=0), U])  # 5 x 4, zero-sum rows!
                h = np.max(all_U @ verts.T, axis=1)
                s = float(np.sum(h))
                if s <= 0:
                    return 1e12
                vol_S = (s ** 4) / (24.0 * d)
                return vol_S / vol_body
            res = minimize(obj, x0, method='BFGS')
            best = min(best, float(res.fun))
        return best

    r_prism = min_simplex_ratio(verts_prism, vol_prism)
    r_cone = min_simplex_ratio(verts_cone, vol_cone)
    assert r_prism >= 64.0 / 27.0 - 1e-6 and abs(r_prism - 64.0 / 27.0) < 1e-3
    assert r_cone >= 4.5 - 1e-6 and abs(r_cone - 4.5) < 1e-2
    print(f"  [OK] Delta_3 x I numerical min = {r_prism:.6f} (exact 64/27 = {64/27:.6f})")
    print(f"  [OK] Cone([0,1]^3) numerical min = {r_cone:.6f} (exact 9/2 = 4.500000)")


if __name__ == "__main__":
    print("====================================================================")
    print("Algebraic, Analytic & Benchmark Verification Suite for R^4 Simplices")
    print("====================================================================")
    check_unrestricted_tangent_theorem()
    check_five_section_equal_opposite()
    check_pentagon_and_popoviciu()
    check_cyclic_2star_and_eigenvalues()
    check_exact_prism_and_cone_equalities()
    print("\nALL ANALYTIC, ALGEBRAIC, AND BENCHMARK CHECKS PASSED.")

#!/usr/bin/env python3
"""
Exact and Numerical Verification Suite for:
"Sub-N^{omega/2} Group Fourier Transforms on Rank-2 Linear and Twisted Rank-1
 Simple Groups of Lie Type, with Quasi-Linear Congruence Lifts"

Verifies:
  1. Disjoint 3-cell mirabolic decomposition G = P |_| (P s_1 V_1) |_| (P s H_2)
     on SL_3(F_2) (order 168), SL_3(F_3) (order 5,616), and PGL_3(F_3) (order 5,616).
  2. Unitary Q_s-adapted basis B_Q on the generic mirabolic representation T of M_3,
     identical Q_s-action across all (q-1) copies of Omega, and separable H_2 phase.
  3. Exact Bessel-Kloosterman closed-form kernel W_pi(m_1, m_2) (including the b = 0
     degenerate boundary locus) across all elements of M_3(F_3) and M_3(F_5), plus
     cuspidal unitarity, involutivity, and Deligne/Soto-Andrade 2D Mellin moduli.
  4. End-to-end fast 3-cell mirabolic Q_s-intertwining transform vs. brute-force
     representation sum on PGL_3(F_3) (order 5,616) for the 27-dimensional irreducible
     Steinberg representation St_3, tested on BOTH the identity delta input
     delta_{I_3} (audit test E9) and a dense random complex vector.
  5. Unitary Borel-Torus Bruhat decomposition, double multiplicity-freeness, and
     T-equivariant block-sparsity on PGU_3(F_2) (order 216) plus Borel Plancherel
     degree identities on Sz(q) and ^2G_2(q).
  6. Adjoint congruence kernel non-invariance on sl_3(F_p) (p = 2, 3) and exact
     rational exponent arithmetic under OpenAI Family 379 and unconditional omega_0.
"""

from fractions import Fraction
import numpy as np


def mat_mul_mod(A, B, p):
    return (A @ B) % p


def mat_det3_mod(A, p):
    d = (
        int(A[0, 0]) * (int(A[1, 1]) * int(A[2, 2]) - int(A[1, 2]) * int(A[2, 1]))
        - int(A[0, 1]) * (int(A[1, 0]) * int(A[2, 2]) - int(A[1, 2]) * int(A[2, 0]))
        + int(A[0, 2]) * (int(A[1, 0]) * int(A[2, 1]) - int(A[1, 1]) * int(A[2, 0]))
    )
    return d % p


def mat_key(A, p):
    return tuple(int(x % p) for x in A.ravel())


def pgl3_key(A, p, inv):
    flat = [int(x % p) for x in A.ravel()]
    for x in reversed(flat):
        if x != 0:
            s = inv[x]
            return tuple((v * s) % p for v in flat)
    raise ValueError("Zero matrix")


# ============================================================================
# 1. Exhaustive 3-Cell Mirabolic Partition Check on SL_3(F_p) and PGL_3(F_p)
# ============================================================================
def verify_mirabolic_partition(p):
    inv = {x: pow(x, p - 2, p) for x in range(1, p)}

    P_sl3 = []
    for a in range(p):
        for b in range(p):
            for c in range(p):
                for d in range(p):
                    det2 = (a * d - b * c) % p
                    if det2 == 0:
                        continue
                    d3 = inv[det2]
                    for e in range(p):
                        for f in range(p):
                            M = np.array([[a, b, e], [c, d, f], [0, 0, d3]], dtype=int)
                            P_sl3.append(M)

    s = np.array([[0, 0, 1], [0, p - 1, 0], [1, 0, 0]], dtype=int)
    w12 = np.array([[0, 1, 0], [p - 1, 0, 0], [0, 0, 1]], dtype=int)
    w12_inv = np.array([[0, p - 1, 0], [1, 0, 0], [0, 0, 1]], dtype=int)
    s1 = mat_mul_mod(mat_mul_mod(w12, s, p), w12_inv, p)
    assert np.array_equal(
        s1, np.array([[p - 1, 0, 0], [0, 0, p - 1], [0, p - 1, 0]], dtype=int)
    )

    V1 = [np.array([[1, 0, 0], [0, 1, z], [0, 0, 1]], dtype=int) for z in range(p)]
    H2 = [
        np.array([[1, u, z], [0, 1, 0], [0, 0, 1]], dtype=int)
        for u in range(p)
        for z in range(p)
    ]

    cell0 = {mat_key(M, p) for M in P_sl3}
    cell1 = set()
    for M in P_sl3:
        Ms1 = mat_mul_mod(M, s1, p)
        for v in V1:
            cell1.add(mat_key(mat_mul_mod(Ms1, v, p), p))
    cell2 = set()
    for M in P_sl3:
        Ms = mat_mul_mod(M, s, p)
        for h in H2:
            cell2.add(mat_key(mat_mul_mod(Ms, h, p), p))

    expected_order = (p**3 - 1) * (p**3 - p) * (p**3 - p**2) // (p - 1)
    assert len(cell0) == len(P_sl3)
    assert len(cell1) == len(P_sl3) * p
    assert len(cell2) == len(P_sl3) * (p**2)
    assert cell0.isdisjoint(cell1)
    assert cell0.isdisjoint(cell2)
    assert cell1.isdisjoint(cell2)
    union_all = cell0 | cell1 | cell2
    assert len(union_all) == expected_order
    print(
        f"[PASS] SL_3(F_{p}) 3-cell mirabolic partition exact: "
        f"|P|={len(cell0)}, |Ps_1V_1|={len(cell1)}, |PsH_2|={len(cell2)}, total={len(union_all)}"
    )


# ============================================================================
# 2 & 3. Unitary Q_s-Basis, Separable H_2 Phase, and Bessel-Kloosterman Kernel
# ============================================================================
def build_mirabolic_T_and_Q_basis(p):
    inv = {x: pow(x, p - 2, p) for x in range(1, p)}
    omega = np.exp(2j * np.pi / p)

    def psi(x):
        return omega ** (x % p)

    gl2_reps = []
    for a in range(1, p):
        for c in range(p):
            for d in range(1, p):
                gl2_reps.append((a, 0, c, d))
    for b in range(1, p):
        for c in range(1, p):
            gl2_reps.append((0, b, c, 0))
    dimT = len(gl2_reps)
    rep_idx = {r: i for i, r in enumerate(gl2_reps)}

    def factor_gl2_U2(A, B, C, D):
        if A % p != 0:
            a = A % p
            c = C % p
            x = (B * inv[a]) % p
            d = (D - c * x) % p
            return (a, 0, c, d), x
        c = C % p
        b = B % p
        x = (D * inv[c]) % p
        return (0, b, c, 0), x

    def T_mat(a, b, c, d, e, f):
        M = np.zeros((dimT, dimT), dtype=np.complex128)
        for j, (a2, b2, c2, d2) in enumerate(gl2_reps):
            A = (a * a2 + b * c2) % p
            B = (a * b2 + b * d2) % p
            C = (c * a2 + d * c2) % p
            D = (c * b2 + d * d2) % p
            R1, x = factor_gl2_U2(A, B, C, D)
            ra, rb, rc, rd = R1
            detR = (ra * rd - rb * rc) % p
            z = ((-rc * e + ra * f) * inv[detR]) % p
            M[rep_idx[R1], j] = psi(x + z)
        return M

    U = np.zeros((dimT, dimT), dtype=np.complex128)
    col_labels = []
    col = 0
    for m in range(1, p):
        for alpha in range(1, p):
            for beta in range(1, p):
                a2 = (m * alpha * inv[beta]) % p
                k = (beta * inv[m]) % p
                d2 = inv[beta]
                for c2 in range(p):
                    U[rep_idx[(a2, 0, c2, d2)], col] = psi(-k * c2) / np.sqrt(p)
                col_labels.append(("Omega", m, alpha, beta))
                col += 1
    for a2 in range(1, p):
        for d2 in range(1, p):
            for c2 in range(p):
                U[rep_idx[(a2, 0, c2, d2)], col] = 1.0 / np.sqrt(p)
            col_labels.append(("Alpha0", 0, a2, d2))
            col += 1
    for b2 in range(1, p):
        for c2 in range(1, p):
            U[rep_idx[(0, b2, c2, 0)], col] = 1.0
            col_labels.append(("Beta0", 0, b2, c2))
            col += 1

    assert col == dimT
    unit_err = np.max(np.abs(U.conj().T @ U - np.eye(dimT)))
    assert unit_err < 1e-12

    sep_err = 0.0
    for u in range(p):
        for z_val in range(p):
            Mh = T_mat(1, u, 0, 1, z_val, 0)
            for j, (a2, b2, c2, d2) in enumerate(gl2_reps):
                if b2 != 0 or c2 == 0:
                    continue
                a1 = (a2 + u * c2) % p
                if a1 == 0:
                    continue
                delta2 = (a2 * d2) % p
                d1 = (delta2 * inv[a1]) % p
                i = rep_idx[(a1, 0, c2, d1)]
                phase_sep = (
                    (delta2 * inv[c2]) * (inv[a2] - inv[a1]) - (c2 * inv[delta2]) * z_val
                ) % p
                sep_err = max(sep_err, abs(Mh[i, j] - psi(phase_sep)))
    assert sep_err < 1e-12
    return gl2_reps, rep_idx, T_mat, U, col_labels


def verify_bessel_kloosterman_and_cuspidal(p):
    inv = {x: pow(x, p - 2, p) for x in range(1, p)}
    omega = np.exp(2j * np.pi / p)

    def psi(x):
        return omega ** (x % p)

    _, _, T_mat, U, _ = build_mirabolic_T_and_Q_basis(p)
    dim_omega = (p - 1) ** 2

    rng = np.random.default_rng(100 + p)
    q_err = 0.0
    for _ in range(8):
        t1, t2 = int(rng.integers(1, p)), int(rng.integers(1, p))
        c, f = int(rng.integers(0, p)), int(rng.integers(0, p))
        Mq = U.conj().T @ T_mat(t1, 0, c, t2, 0, f) @ U
        B0 = Mq[0:dim_omega, 0:dim_omega]
        for m_idx in range(1, p - 1):
            Bm = Mq[
                m_idx * dim_omega : (m_idx + 1) * dim_omega,
                m_idx * dim_omega : (m_idx + 1) * dim_omega,
            ]
            q_err = max(q_err, np.max(np.abs(Bm - B0)))
    assert q_err < 1e-12

    def gl3_class(G):
        tr1 = int((G[0, 0] + G[1, 1] + G[2, 2]) % p)
        m01 = G[0, 0] * G[1, 1] - G[0, 1] * G[1, 0]
        m02 = G[0, 0] * G[2, 2] - G[0, 2] * G[2, 0]
        m12 = G[1, 1] * G[2, 2] - G[1, 2] * G[2, 1]
        tr2 = int((m01 + m02 + m12) % p)
        detG = mat_det3_mod(G, p)
        ranks = []
        for lam in range(p):
            if (lam**3 - tr1 * lam**2 + tr2 * lam - detG) % p == 0:
                if (3 * lam**2 - 2 * tr1 * lam + tr2) % p == 0:
                    M = (G - lam * np.eye(3, dtype=int)) % p
                    if np.all(M == 0):
                        rk = 0
                    else:
                        has2 = any(
                            (M[r1, c1] * M[r2, c2] - M[r1, c2] * M[r2, c1]) % p != 0
                            for r1 in range(3)
                            for r2 in range(r1 + 1, 3)
                            for c1 in range(3)
                            for c2 in range(c1 + 1, 3)
                        )
                        rk = 2 if has2 else 1
                    ranks.append((lam, rk))
        return (tr1, tr2, detG, tuple(ranks))

    dimT = (p - 1) * (p * p - 1)
    M3_Order = (p**2) * (p**2 - 1) * (p**2 - p)
    class_weights = {(m1, m2): {} for m1 in range(1, p) for m2 in range(1, p)}
    b_ne0_err = 0.0
    b_eq0_err = 0.0

    for a in range(p):
        for b in range(p):
            for c in range(p):
                for d in range(p):
                    det2 = (a * d - b * c) % p
                    if det2 == 0:
                        continue
                    for e in range(p):
                        for f in range(p):
                            G_mat = np.array(
                                [[e, (p - b) % p, a], [f, (p - d) % p, c], [1, 0, 0]],
                                dtype=int,
                            )
                            cls = gl3_class(G_mat)
                            tr1, tr2, _, _ = cls
                            for m1 in range(1, p):
                                m2 = (p - (det2 * m1) % p) % p
                                k1 = inv[m1]
                                k2 = (p - inv[m2]) % p
                                val = 0j
                                for c1 in range(p):
                                    A = (a * m1 + b * c1) % p
                                    if A != m2:
                                        continue
                                    C = (c * m1 + d * c1) % p
                                    x = (b * inv[m2]) % p
                                    z = (C * e * inv[m2] - f) % p
                                    val += psi((k2 * C + x + z - k1 * c1) % p) / p
                                if b != 0:
                                    pred = (
                                        psi(
                                            (
                                                b * inv[m2]
                                                + (tr1 - tr2 - 1 - m2 * inv[m1]) * inv[b]
                                            )
                                            % p
                                        )
                                        / p
                                    )
                                    b_ne0_err = max(b_ne0_err, abs(val - pred))
                                else:
                                    r_ratio = (m2 * inv[m1]) % p
                                    if a == r_ratio and d == p - 1 and e == (1 - r_ratio) % p:
                                        pred0 = psi((-c - f) % p)
                                    else:
                                        pred0 = 0j
                                    b_eq0_err = max(b_eq0_err, abs(val - pred0))
                                if abs(val) > 1e-14:
                                    class_weights[(m1, m2)][cls] = (
                                        class_weights[(m1, m2)].get(cls, 0j)
                                        + np.conj(val) * dimT / M3_Order
                                    )

    assert b_ne0_err < 1e-13 and b_eq0_err < 1e-13

    irr_poly = next(
        (c1, c0)
        for c1 in range(p)
        for c0 in range(1, p)
        if all((x**3 + c1 * x + c0) % p != 0 for x in range(p))
    )
    c1_poly, c0_poly = irr_poly

    def mul3(u, v):
        r = [0, 0, 0, 0, 0]
        for i in range(3):
            for j in range(3):
                r[i + j] += u[i] * v[j]
        r[2] -= c1_poly * r[4]
        r[1] -= c0_poly * r[4]
        r[1] -= c1_poly * r[3]
        r[0] -= c0_poly * r[3]
        return (r[0] % p, r[1] % p, r[2] % p)

    order3 = p**3 - 1
    elems3 = [
        (a0, a1, a2)
        for a0 in range(p)
        for a1 in range(p)
        for a2 in range(p)
        if (a0, a1, a2) != (0, 0, 0)
    ]
    gen3 = None
    for e in elems3:
        cur = (1, 0, 0)
        for k in range(1, order3 + 1):
            cur = mul3(cur, e)
            if cur == (1, 0, 0):
                if k == order3:
                    gen3 = e
                break
        if gen3:
            break

    exp_tbl = {}
    cur = (1, 0, 0)
    for k in range(order3):
        exp_tbl[k] = cur
        cur = mul3(cur, gen3)

    irred_cubics = {}
    for k in range(order3):
        if k % (p**2 + p + 1) == 0:
            continue
        x, xp, xp2 = exp_tbl[k], exp_tbl[(k * p) % order3], exp_tbl[(k * p * p) % order3]
        tr1 = (x[0] + xp[0] + xp2[0]) % p
        tr2 = (mul3(x, xp)[0] + mul3(x, xp2)[0] + mul3(xp, xp2)[0]) % p
        detG = mul3(mul3(x, xp), xp2)[0] % p
        irred_cubics[(tr1, tr2, detG)] = (k, (k * p) % order3, (k * p * p) % order3)

    zeta3 = np.exp(2j * np.pi / order3)
    L_cusp = next(
        L for L in range(p - 1, order3, p - 1) if (L * (p - 1)) % order3 != 0
    )

    def chi_cusp(cls):
        tr1, tr2, detG, ranks = cls
        if (tr1, tr2, detG) in irred_cubics:
            k0, k1, k2 = irred_cubics[(tr1, tr2, detG)]
            return zeta3 ** (L_cusp * k0) + zeta3 ** (L_cusp * k1) + zeta3 ** (L_cusp * k2)
        for lam, rk in ranks:
            if (3 * lam) % p == tr1 and (3 * lam * lam) % p == tr2 and (lam**3) % p == detG:
                return (p - 1) * (p * p - 1) if rk == 0 else (-(p - 1) if rk == 1 else 1)
        return 0j

    W_cusp = np.zeros((p - 1, p - 1), dtype=np.complex128)
    for m1 in range(1, p):
        for m2 in range(1, p):
            W_cusp[m1 - 1, m2 - 1] = sum(
                w * chi_cusp(cls) for cls, w in class_weights[(m1, m2)].items()
            )

    u_err = np.max(np.abs(W_cusp.conj().T @ W_cusp - np.eye(p - 1)))
    i_err = np.max(np.abs(W_cusp @ W_cusp - np.eye(p - 1)))
    assert u_err < 1e-12 and i_err < 1e-12

    g1 = next(
        cand
        for cand in range(2, p)
        if len({pow(cand, k, p) for k in range(p - 1)}) == p - 1
    )
    P_ord = [pow(g1, j, p) - 1 for j in range(p - 1)]
    W_cyc = W_cusp[np.ix_(P_ord, P_ord)]
    F1 = np.fft.fft(np.eye(p - 1))
    M_mellin = (F1 @ W_cyc @ F1) / (p - 1)
    mod_err = 0.0
    for i in range(p - 1):
        for j in range(p - 1):
            expected_mod = 1.0 / (p - 1) if (i + j) % (p - 1) == 0 else np.sqrt(p) / (p - 1)
            mod_err = max(mod_err, abs(abs(M_mellin[i, j]) - expected_mod))
    assert mod_err < 1e-12
    print(
        f"[PASS] PGL_3(F_{p}) Bessel-Kloosterman & Mellin check: "
        f"b!=0 err={b_ne0_err:.1e}, b=0 err={b_eq0_err:.1e}, "
        f"cusp unitarity={u_err:.1e}, Mellin modulus err={mod_err:.1e}"
    )


# ============================================================================
# 4. End-to-End Fast 3-Cell Mirabolic Transform on PGL_3(F_3) (|G| = 5,616)
# ============================================================================
def verify_end_to_end_pgl3_f3():
    p = 3
    inv = {1: 1, 2: 2}

    P_elems = []
    for a in range(p):
        for b in range(p):
            for c in range(p):
                for d in range(p):
                    if (a * d - b * c) % p == 0:
                        continue
                    for e in range(p):
                        for f in range(p):
                            P_elems.append(
                                np.array([[a, b, e], [c, d, f], [0, 0, 1]], dtype=int)
                            )
    assert len(P_elems) == 432
    P_map = {pgl3_key(M, p, inv): idx for idx, M in enumerate(P_elems)}

    s = np.array([[0, 0, 1], [0, p - 1, 0], [1, 0, 0]], dtype=int)
    w12 = np.array([[0, 1, 0], [p - 1, 0, 0], [0, 0, 1]], dtype=int)
    w12_inv = np.array([[0, p - 1, 0], [1, 0, 0], [0, 0, 1]], dtype=int)
    s1 = mat_mul_mod(mat_mul_mod(w12, s, p), w12_inv, p)
    V1 = [np.array([[1, 0, 0], [0, 1, z], [0, 0, 1]], dtype=int) for z in range(p)]
    H2 = [
        np.array([[1, u, z], [0, 1, 0], [0, 0, 1]], dtype=int)
        for u in range(p)
        for z in range(p)
    ]

    G_elems = []
    for M in P_elems:
        G_elems.append(M)
    for M in P_elems:
        Ms1 = mat_mul_mod(M, s1, p)
        for v in V1:
            G_elems.append(mat_mul_mod(Ms1, v, p))
    for M in P_elems:
        Ms = mat_mul_mod(M, s, p)
        for h in H2:
            G_elems.append(mat_mul_mod(Ms, h, p))

    G_keys = [pgl3_key(M, p, inv) for M in G_elems]
    assert len(set(G_keys)) == 5616, "PGL_3(F_3) 3-cell partition not bijective!"

    lines2 = [(1, 0), (0, 1), (1, 1), (1, 2)]

    def line2_idx(v0, v1):
        v0, v1 = v0 % p, v1 % p
        if v0 == 0:
            return 1
        return lines2.index((1, (v1 * inv[v0]) % p))

    B_st2 = np.array(
        [[1, -1, 0, 0], [1, 1, -2, 0], [1, 1, 1, -3]],
        dtype=np.float64,
    )
    for r in range(3):
        B_st2[r] /= np.linalg.norm(B_st2[r])

    def st2_mat(a, b, c, d):
        perm = np.zeros((4, 4), dtype=np.float64)
        for j, (x0, x1) in enumerate(lines2):
            y0 = (a * x0 + b * x1) % p
            y1 = (c * x0 + d * x1) % p
            perm[line2_idx(y0, y1), j] = 1.0
        return B_st2 @ perm @ B_st2.T

    coset_reps = [np.eye(3, dtype=int)]
    for z in range(p):
        coset_reps.append(mat_mul_mod(s1, V1[z], p))
    for h in H2:
        coset_reps.append(mat_mul_mod(s, h, p))

    def inv3_mod(M):
        det = mat_det3_mod(M, p)
        adj = np.zeros((3, 3), dtype=int)
        for r in range(3):
            for c in range(3):
                sub = np.delete(np.delete(M, r, axis=0), c, axis=1)
                cof = (sub[0, 0] * sub[1, 1] - sub[0, 1] * sub[1, 0]) * (
                    1 if (r + c) % 2 == 0 else -1
                )
                adj[c, r] = (cof * inv[det]) % p
        return adj

    left_reps = [inv3_mod(R) for R in coset_reps]
    left_invs = [inv3_mod(L) for L in left_reps]

    def factor_left_P(M):
        for i, Linv in enumerate(left_invs):
            prod = mat_mul_mod(Linv, M, p)
            if prod[2, 0] == 0 and prod[2, 1] == 0:
                s33 = inv[int(prod[2, 2])]
                return i, (prod * s33) % p
        raise RuntimeError("Failed left P factorization")

    def pi39_mat(M):
        out = np.zeros((39, 39), dtype=np.complex128)
        for j, Lj in enumerate(left_reps):
            i, p_el = factor_left_P(mat_mul_mod(M, Lj, p))
            blk = st2_mat(int(p_el[0, 0]), int(p_el[0, 1]), int(p_el[1, 0]), int(p_el[1, 1]))
            out[3 * i : 3 * (i + 1), 3 * j : 3 * (j + 1)] = blk
        return out

    rng = np.random.default_rng(777)
    H_rand = rng.standard_normal((39, 39)) + 1j * rng.standard_normal((39, 39))
    H_rand = H_rand + H_rand.conj().T
    pi39_all = [pi39_mat(M) for M in G_elems]
    H_comm = sum(R_g @ H_rand @ R_g.conj().T for R_g in pi39_all) / len(G_elems)
    evals, evecs = np.linalg.eigh(H_comm)
    rounded = np.round(evals, 6)
    vals, counts = np.unique(rounded, return_counts=True)
    idx27 = np.where(np.abs(evals - vals[np.where(counts == 27)[0][0]]) < 1e-4)[0]
    assert len(idx27) == 27
    V27_raw = evecs[:, idx27]

    _, _, T_mat, U_Q, _ = build_mirabolic_T_and_Q_basis(p)
    st3_P = [V27_raw.conj().T @ pi39_all[p_idx] @ V27_raw for p_idx in range(len(P_elems))]
    TU_P = [
        U_Q.conj().T
        @ T_mat(
            int(M[0, 0]), int(M[0, 1]), int(M[1, 0]), int(M[1, 1]), int(M[0, 2]), int(M[1, 2])
        )
        @ U_Q
        for M in P_elems
    ]

    proj0 = sum(
        (16.0 / 432.0) * np.conj(TU_P[p_idx][0, 0]) * st3_P[p_idx] for p_idx in range(432)
    )
    u_svd, s_svd, _ = np.linalg.svd(proj0)
    assert s_svd[0] > 0.99
    v0 = u_svd[:, 0]

    Basis_T = np.zeros((27, 16), dtype=np.complex128)
    for i in range(16):
        Basis_T[:, i] = sum(
            (16.0 / 432.0) * np.conj(TU_P[p_idx][i, 0]) * (st3_P[p_idx] @ v0)
            for p_idx in range(432)
        )
    assert np.max(np.abs(Basis_T.conj().T @ Basis_T - np.eye(16))) < 1e-12

    P_perp = np.eye(27, dtype=np.complex128) - Basis_T @ Basis_T.conj().T
    P_V2 = np.zeros((27, 27), dtype=np.complex128)
    for e in range(p):
        for f in range(p):
            p_idx = P_map[pgl3_key(np.array([[1, 0, e], [0, 1, f], [0, 0, 1]], dtype=int), p, inv)]
            P_V2 += st3_P[p_idx]
    P_V2 /= 9.0
    u_st2, _, _ = np.linalg.svd(P_perp @ P_V2 @ P_perp)
    Basis_St2 = u_st2[:, :3]
    P_xi = P_perp - Basis_St2 @ Basis_St2.conj().T
    u_xi, _, _ = np.linalg.svd(P_xi)
    Basis_Xi = u_xi[:, :8]

    Basis_27 = np.hstack([Basis_T, Basis_Xi, Basis_St2])
    assert np.max(np.abs(Basis_27.conj().T @ Basis_27 - np.eye(27))) < 1e-12
    V_final = V27_raw @ Basis_27

    pi_all = [V_final.conj().T @ M39 @ V_final for M39 in pi39_all]
    pi_P = pi_all[:432]
    pi_s = V_final.conj().T @ pi39_mat(s) @ V_final

    blk_err = max(
        np.max(np.abs(M[:16, 16:])) + np.max(np.abs(M[16:24, 24:])) for M in pi_P
    )
    assert blk_err < 1e-12

    pi_s_TT = pi_s[:16, :16]
    Perm_tau = np.array(
        [[0, 0, 0, 1], [0, 1, 0, 0], [0, 0, 1, 0], [1, 0, 0, 0]], dtype=np.complex128
    )
    W_st3 = np.zeros((2, 2), dtype=np.complex128)
    for m1 in range(2):
        for m2 in range(2):
            blk = pi_s_TT[4 * m1 : 4 * (m1 + 1), 4 * m2 : 4 * (m2 + 1)]
            W_st3[m1, m2] = blk[0, 3]
            assert np.max(np.abs(blk - W_st3[m1, m2] * Perm_tau)) < 1e-12

    assert np.max(np.abs(pi_s_TT[:8, 8:])) < 1e-12
    assert np.max(np.abs(pi_s_TT[8:, :8])) < 1e-12

    w12inv_v1_p_idx = [P_map[pgl3_key(mat_mul_mod(w12_inv, v, p), p, inv)] for v in V1]
    h2_p_idx = [P_map[pgl3_key(h, p, inv)] for h in H2]
    right_mul_w12 = [P_map[pgl3_key(mat_mul_mod(M, w12, p), p, inv)] for M in P_elems]

    def fast_mirabolic_eval_st3(f_vec):
        f_P0 = f_vec[:432]
        out = sum(f_P0[idx] * pi_P[idx] for idx in range(432) if f_P0[idx] != 0)
        if isinstance(out, int):
            out = np.zeros((27, 27), dtype=np.complex128)

        slices = []
        for z_idx in range(3):
            f_slice = np.zeros(432, dtype=np.complex128)
            for p_idx in range(432):
                f_slice[right_mul_w12[p_idx]] += f_vec[432 + p_idx * 3 + z_idx]
            M_slice = sum(f_slice[idx] * pi_P[idx] for idx in range(432) if f_slice[idx] != 0)
            if not isinstance(M_slice, int):
                slices.append((M_slice, pi_P[w12inv_v1_p_idx[z_idx]]))

        offset2 = 432 + 432 * 3
        for h_idx in range(9):
            f_slice = np.array(
                [f_vec[offset2 + p_idx * 9 + h_idx] for p_idx in range(432)],
                dtype=np.complex128,
            )
            M_slice = sum(f_slice[idx] * pi_P[idx] for idx in range(432) if f_slice[idx] != 0)
            if not isinstance(M_slice, int):
                slices.append((M_slice, pi_P[h2_p_idx[h_idx]]))

        G_tensor = np.zeros((2, 2, 16, 16), dtype=np.complex128)
        boundary_TT = np.zeros((16, 16), dtype=np.complex128)
        pi_s_bound = pi_s_TT[8:, 8:]

        for M_L, M_R in slices:
            ML_T = M_L[:16, :16]
            MR_T = M_R[:16, :16]
            for m1 in range(2):
                L_blk = ML_T[:, 4 * m1 : 4 * (m1 + 1)] @ Perm_tau
                for m2 in range(2):
                    G_tensor[m1, m2] += L_blk @ MR_T[4 * m2 : 4 * (m2 + 1), :]
            boundary_TT += ML_T[:, 8:] @ pi_s_bound @ MR_T[8:, :]

        TT_fast = (W_st3.reshape(1, 4) @ G_tensor.reshape(4, 256)).reshape(16, 16) + boundary_TT
        out[:16, :16] += TT_fast

        for M_L, M_R in slices:
            out[:16, 16:] += M_L[:16, :16] @ pi_s[:16, 16:] @ M_R[16:, 16:]
            out[16:, :16] += M_L[16:, 16:] @ pi_s[16:, :16] @ M_R[:16, :16]
            out[16:, 16:] += M_L[16:, 16:] @ pi_s[16:, 16:] @ M_R[16:, 16:]
        return out

    f_delta = np.zeros(5616, dtype=np.complex128)
    id_idx = next(
        i for i, k in enumerate(G_keys) if k == pgl3_key(np.eye(3, dtype=int), p, inv)
    )
    f_delta[id_idx] = 1.0
    err_delta = np.max(np.abs(fast_mirabolic_eval_st3(f_delta) - np.eye(27)))
    assert err_delta < 1e-12

    f_rand = rng.standard_normal(5616) + 1j * rng.standard_normal(5616)
    out_fast = fast_mirabolic_eval_st3(f_rand)
    out_brute = sum(f_rand[i] * pi_all[i] for i in range(5616))
    err_rand = np.max(np.abs(out_fast - out_brute))
    assert err_rand < 1e-11
    print(
        f"[PASS] End-to-end 3-cell Mirabolic FFT on PGL_3(F_3) (|G|=5,616, dim=27 Steinberg): "
        f"delta_I3 err={err_delta:.1e}, random f err={err_rand:.1e}"
    )


# ============================================================================
# 5. Unitary PGU_3(F_2) Check + Sz(q) and ^2G_2(q) Borel Plancherel Checks
# ============================================================================
def verify_unitary_pgu3_f2():
    add4 = np.array([[0, 1, 2, 3], [1, 0, 3, 2], [2, 3, 0, 1], [3, 2, 1, 0]], dtype=int)
    mul4 = np.array([[0, 0, 0, 0], [0, 1, 2, 3], [0, 2, 3, 1], [0, 3, 1, 2]], dtype=int)
    conj4 = np.array([0, 1, 3, 2], dtype=int)
    inv4 = {1: 1, 2: 3, 3: 2}

    def mat_mul4(A, B):
        C = np.zeros((A.shape[0], B.shape[1]), dtype=int)
        for i in range(A.shape[0]):
            for j in range(B.shape[1]):
                acc = 0
                for k in range(3):
                    acc = add4[acc, mul4[A[i, k], B[k, j]]]
                C[i, j] = acc
        return C

    def mat_dag4(A):
        return conj4[A.T]

    J = np.array([[0, 0, 1], [0, 1, 0], [1, 0, 0]], dtype=int)
    pgu_dict = {}
    for entries in range(4**9):
        M = np.zeros((3, 3), dtype=int)
        tmp = entries
        for r in range(3):
            for c in range(3):
                M[r, c] = tmp & 3
                tmp >>= 2
        if np.array_equal(mat_mul4(mat_dag4(M), mat_mul4(J, M)), J):
            flat = list(M.ravel())
            last_nz = next(x for x in reversed(flat) if x != 0)
            s_inv = inv4[last_nz]
            key = tuple(int(mul4[x, s_inv]) for x in flat)
            if key not in pgu_dict:
                pgu_dict[key] = np.array(key, dtype=int).reshape(3, 3)

    assert len(pgu_dict) == 216
    B_keys = {k for k, M in pgu_dict.items() if M[1, 0] == 0 and M[2, 0] == 0 and M[2, 1] == 0}
    U_keys = {
        k
        for k in B_keys
        if pgu_dict[k][0, 0] == 1 and pgu_dict[k][1, 1] == 1 and pgu_dict[k][2, 2] == 1
    }
    T_keys = {
        k
        for k in B_keys
        if pgu_dict[k][0, 1] == 0 and pgu_dict[k][0, 2] == 0 and pgu_dict[k][1, 2] == 0
    }
    assert len(B_keys) == 24 and len(U_keys) == 8 and len(T_keys) == 3

    w_mat = np.array([[0, 0, 1], [0, 1, 0], [1, 0, 0]], dtype=int)

    def norm_key4(M):
        flat = list(M.ravel())
        s_inv = inv4[next(x for x in reversed(flat) if x != 0)]
        return tuple(int(mul4[x, s_inv]) for x in flat)

    BwU = set()
    for kb in B_keys:
        bw = mat_mul4(pgu_dict[kb], w_mat)
        for ku in U_keys:
            BwU.add(norm_key4(mat_mul4(bw, pgu_dict[ku])))
    assert len(BwU) == 192 and B_keys.isdisjoint(BwU) and len(B_keys | BwU) == 216

    iso_pts = sorted(
        {
            norm_key4(np.array([[x, y, z], [0, 0, 0], [0, 0, 0]], dtype=int))[:3]
            for x in range(4)
            for y in range(4)
            for z in range(4)
            if (x, y, z) != (0, 0, 0)
            and add4[add4[mul4[conj4[x], z], mul4[conj4[y], y]], mul4[conj4[z], x]] == 0
        }
    )
    assert len(iso_pts) == 9
    B_st = np.zeros((8, 9), dtype=np.float64)
    for r in range(8):
        B_st[r, : r + 1] = 1.0
        B_st[r, r + 1] = -(r + 1)
        B_st[r] /= np.linalg.norm(B_st[r])

    def st_pgu(M):
        P9 = np.zeros((9, 9), dtype=np.complex128)
        for j, pt in enumerate(iso_pts):
            v = np.array([[pt[0]], [pt[1]], [pt[2]]], dtype=int)
            Mv = mat_mul4(M, v).ravel()
            s_inv = inv4[next(x for x in reversed(Mv) if x != 0)]
            img = tuple(int(mul4[x, s_inv]) for x in Mv)
            P9[iso_pts.index(img), j] = 1.0
        return B_st @ P9 @ B_st.T

    id_key4 = norm_key4(np.eye(3, dtype=int))
    t_gen_key = next(k for k in T_keys if k != id_key4)
    T_op = st_pgu(pgu_dict[t_gen_key])
    z3 = np.exp(2j * np.pi / 3)
    cols_T = []
    eig_slices = []
    start = 0
    for r in range(3):
        Pr = (np.eye(8) + (z3 ** (-r)) * T_op + (z3 ** (-2 * r)) * (T_op @ T_op)) / 3.0
        u_r, s_r, _ = np.linalg.svd(Pr)
        rk = int(np.sum(s_r > 0.5))
        cols_T.append(u_r[:, :rk])
        eig_slices.append((start, start + rk))
        start += rk
    V_T = np.hstack(cols_T)
    assert np.max(np.abs(V_T.conj().T @ V_T - np.eye(8))) < 1e-12

    W_adapted = V_T.conj().T @ st_pgu(w_mat) @ V_T
    off_err = 0.0
    for r1, (a1, b1) in enumerate(eig_slices):
        for r2, (a2, b2) in enumerate(eig_slices):
            if r1 != r2:
                off_err = max(off_err, np.max(np.abs(W_adapted[a1:b1, a2:b2])))
    assert off_err < 1e-12
    # Also verify end-to-end Bruhat T-equivariant transform on PGU_3(F_2) (|G|=216, dim=8 Steinberg)
    rng_u = np.random.default_rng(2026)
    B_list = sorted(B_keys)
    U_list = sorted(U_keys)
    st_B = [V_T.conj().T @ st_pgu(pgu_dict[kb]) @ V_T for kb in B_list]
    st_U = [V_T.conj().T @ st_pgu(pgu_dict[ku]) @ V_T for ku in U_list]
    f_pgu = {k: (rng_u.standard_normal() + 1j * rng_u.standard_normal()) for k in pgu_dict}
    brute_pgu = sum(f_pgu[k] * (V_T.conj().T @ st_pgu(M) @ V_T) for k, M in pgu_dict.items())
    fast_pgu = sum(f_pgu[kb] * st_B[i] for i, kb in enumerate(B_list))
    # Big cell B w U contracted ONLY through the 3 diagonal T-eigenspace blocks of W_adapted!
    for a, b in eig_slices:
        W_blk = W_adapted[a:b, a:b]
        # Sum over (b_el, u_el)
        G_blk = np.zeros((b - a, 8, b - a, 8), dtype=np.complex128)
        for i, kb in enumerate(B_list):
            bw = mat_mul4(pgu_dict[kb], w_mat)
            Lb = st_B[i][:, a:b]  # 8 x rk
            for j, ku in enumerate(U_list):
                k_g = norm_key4(mat_mul4(bw, pgu_dict[ku]))
                Ru = st_U[j][a:b, :]  # rk x 8
                # accumulate f(b w u) * Lb[:, alpha] * Ru[beta, :]
                G_blk += f_pgu[k_g] * np.einsum("ia,bj->aibj", Lb, Ru)
        # Contract rk x rk W_blk against G_blk
        fast_pgu += np.einsum("ab,aibj->ij", W_blk, G_blk)
    pgu_e2e_err = np.max(np.abs(fast_pgu - brute_pgu))
    assert pgu_e2e_err < 1e-12
    print(
        f"[PASS] PGU_3(F_2) (|G|=216) Bruhat & T-equivariant FFT: "
        f"T-dims={[b-a for a,b in eig_slices]}, off-block={off_err:.1e}, end-to-end={pgu_e2e_err:.1e}"
    )


def verify_suzuki_and_ree_borel_identities():
    for m in [1, 2, 3]:
        q_sz = 2 ** (2 * m + 1)
        r_sz = 2**m
        assert 2 * r_sz * r_sz == q_sz
        sos_sz = (q_sz - 1) + (q_sz - 1) ** 2 + 2 * (r_sz * (q_sz - 1)) ** 2
        assert sos_sz == (q_sz**2) * (q_sz - 1)

        q_ree = 3 ** (2 * m + 1)
        th_ree = 3**m
        assert 3 * th_ree * th_ree == q_ree
        assert np.gcd(3 * th_ree + 2, q_ree - 1) == 1
        sos_ree = (
            (q_ree - 1)
            + (q_ree - 1) ** 2
            + 4 * ((th_ree * (q_ree - 1)) // 2) ** 2
            + 2 * (th_ree * (q_ree - 1)) ** 2
            + (q_ree * (q_ree - 1)) ** 2
        )
        assert sos_ree == (q_ree**3) * (q_ree - 1)
    print(
        "[PASS] Suzuki Sz(q) and Ree ^2G_2(q) Borel Plancherel degree identities verified for m=1,2,3"
    )


# ============================================================================
# 6. Congruence Adjoint Stabilizer Check & Exact Rational Exponent Table
# ============================================================================
def verify_congruence_adjoint_and_exponents():
    for p in [2, 3]:
        basis = []
        for i in range(3):
            for j in range(3):
                if i != j:
                    M = np.zeros((3, 3), dtype=int)
                    M[i, j] = 1
                    basis.append(M)
        for i in range(2):
            M = np.zeros((3, 3), dtype=int)
            M[i, i] = 1
            M[i + 1, i + 1] = p - 1
            basis.append(M)
        assert len(basis) == 8

        gens, gens_inv = [], []
        for i in range(3):
            for j in range(3):
                if i != j:
                    E = np.eye(3, dtype=int)
                    E[i, j] = 1
                    Einv = np.eye(3, dtype=int)
                    Einv[i, j] = p - 1
                    gens.append(E)
                    gens_inv.append(Einv)

        fixed_count = 0
        for mask in range(1, p**8):
            coeffs = []
            tmp = mask
            for _ in range(8):
                coeffs.append(tmp % p)
                tmp //= p
            is_inv = True
            for g, ginv in zip(gens, gens_inv):
                for idx_b, X in enumerate(basis):
                    conjX = mat_mul_mod(mat_mul_mod(g, X, p), ginv, p)
                    c_vec = [
                        int(conjX[r, c])
                        for r in range(3)
                        for c in range(3)
                        if r != c
                    ]
                    c_vec.append(int(conjX[0, 0] % p))
                    c_vec.append(int((-conjX[2, 2]) % p))
                    if sum(coeffs[k] * c_vec[k] for k in range(8)) % p != coeffs[idx_b]:
                        is_inv = False
                        break
                if not is_inv:
                    break
            if is_inv:
                fixed_count += 1
        assert fixed_count == 0

    def omega_f379(x, y, z):
        x, y, z = sorted([Fraction(x), Fraction(y), Fraction(z)], reverse=True)
        num = max(Fraction(0), (x + y) * z - x * y)
        return x + y + (num * num) / (4 * x * y * z)

    assert omega_f379(1, 1, 1) == Fraction(9, 4)
    assert omega_f379(6, 2, 2) == Fraction(49, 6)
    assert omega_f379(6, 2, 2) / 8 == Fraction(49, 48)
    assert (1 + omega_f379(6, 2, 2)) / 9 == Fraction(55, 54)
    assert (2 + omega_f379(4, 2, 2)) / 8 == Fraction(33, 32)
    assert (3 + omega_f379(4, 2, 2)) / 9 == Fraction(37, 36)
    assert omega_f379(3, 2, 2) / 5 == Fraction(16, 15)
    assert omega_f379(4, 3, 3) / 7 == Fraction(121, 112)

    w0 = Fraction(9, 4)
    assert (2 + 3 * w0) / 8 == Fraction(35, 32)
    assert (1 + 2 * w0) / 5 == Fraction(11, 10)
    assert (1 + 3 * w0) / 7 == Fraction(31, 28)
    assert Fraction(49, 48) < Fraction(35, 32) < Fraction(9, 8)
    assert Fraction(33, 32) < Fraction(35, 32) < Fraction(9, 8)
    assert Fraction(16, 15) < Fraction(11, 10) < Fraction(9, 8)
    assert Fraction(121, 112) < Fraction(31, 28) < Fraction(9, 8)
    print(
        "[PASS] Congruence sl_3(F_p) adjoint non-invariance (p=2,3) and all exact rational exponents verified!"
    )


def main():
    print("=" * 76)
    print("PARABOLIC & TWISTED LIE-TYPE GROUP FFT VERIFICATION SUITE")
    print("=" * 76)
    verify_mirabolic_partition(2)
    verify_mirabolic_partition(3)
    verify_bessel_kloosterman_and_cuspidal(3)
    verify_bessel_kloosterman_and_cuspidal(5)
    verify_end_to_end_pgl3_f3()
    verify_unitary_pgu3_f2()
    verify_suzuki_and_ree_borel_identities()
    verify_congruence_adjoint_and_exponents()
    print("=" * 76)
    print("ALL VERIFICATION SUITES PASSED WITH ZERO ERRORS.")
    print("=" * 76)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
Finite examples for io_spectral_complexity.py.
"""

from fractions import Fraction
import math
import numpy as np

from io_spectral_complexity import (
    ExternalMemoryMachine,
    JetElement,
    tripod_rate_D_star,
    tripod_io_lower_bound,
    EpochCheckpointedProgram,
    SimultaneousSpectralRepairWHT,
    external_radix_transpose,
    cache_oblivious_strassen_matmul,
    to_z_order,
    from_z_order,
)


def test_jet2_algebra_homomorphism() -> None:
    print("=== [Test 1] Characteristic-Free Jet Algebra J = K[dX, dY]/((dX)^2, (dY)^2) ===")
    # Test exact Fraction arithmetic AND GF(2) arithmetic!
    m = 2
    nx = ny = m * m
    # Build generic shift (X0, Y0) and rational expression with divisions:
    # R(X, Y) = (X_{00} Y_{00} + X_{01} Y_{10} + 3) / (1 + X_{00} + Y_{11} + X_{01} Y_{10})
    def eval_jet_circuit(x_jets, y_jets):
        three = JetElement(
            Fraction(3),
            np.zeros(nx, dtype=object),
            np.zeros(ny, dtype=object),
            np.zeros((nx, ny), dtype=object),
        )
        one = JetElement(
            Fraction(1),
            np.zeros(nx, dtype=object),
            np.zeros(ny, dtype=object),
            np.zeros((nx, ny), dtype=object),
        )
        num = x_jets[0] * y_jets[0] + x_jets[1] * y_jets[2] + three
        den = one + x_jets[0] + y_jets[3] + x_jets[1] * y_jets[2]
        q1 = num / den
        # Compose multiple rational gates (unbounded depth in cache!)
        q2 = (q1 * q1 + x_jets[2] * y_jets[1]) / (one + q1)
        return q1, q2

    X0 = [Fraction(1, 2), Fraction(-1, 3), Fraction(2, 5), Fraction(1, 7)]
    Y0 = [Fraction(3, 4), Fraction(1, 5), Fraction(-2, 3), Fraction(1, 2)]

    x_jets = []
    y_jets = []
    for i in range(nx):
        lx = np.array([Fraction(1 if j == i else 0) for j in range(nx)], dtype=object)
        zl = np.array([Fraction(0) for _ in range(ny)], dtype=object)
        zb = np.array([[Fraction(0) for _ in range(ny)] for _ in range(nx)], dtype=object)
        x_jets.append(JetElement(X0[i], lx, zl, zb))
    for i in range(ny):
        zl = np.array([Fraction(0) for _ in range(nx)], dtype=object)
        ly = np.array([Fraction(1 if j == i else 0) for j in range(ny)], dtype=object)
        zb = np.array([[Fraction(0) for _ in range(ny)] for _ in range(nx)], dtype=object)
        y_jets.append(JetElement(Y0[i], zl, ly, zb))

    q1, q2 = eval_jet_circuit(x_jets, y_jets)
    # Check multiplicative inverse identity q1 * q1.inv() == 1 in J!
    prod_id = q1 * q1.inv()
    assert prod_id.c0 == Fraction(1)
    assert all(v == 0 for v in prod_id.lin_x)
    assert all(v == 0 for v in prod_id.lin_y)
    assert all(prod_id.bilin_xy[r, c] == 0 for r in range(nx) for c in range(ny))

    # Verify against exact multivariate mixed partial d^2 R / (dX_i dY_j) at (X0, Y0)!
    def R_scalar(xv, yv):
        num = xv[0] * yv[0] + xv[1] * yv[2] + 3.0
        den = 1.0 + xv[0] + yv[3] + xv[1] * yv[2]
        q1_s = num / den
        return (q1_s * q1_s + xv[2] * yv[1]) / (1.0 + q1_s)

    x0_f = np.array([float(v) for v in X0])
    y0_f = np.array([float(v) for v in Y0])
    h = 1e-4
    for i in range(nx):
        for j in range(ny):
            dx = np.zeros(nx); dx[i] = h
            dy = np.zeros(ny); dy[j] = h
            mixed = (
                R_scalar(x0_f + dx, y0_f + dy)
                - R_scalar(x0_f + dx, y0_f - dy)
                - R_scalar(x0_f - dx, y0_f + dy)
                + R_scalar(x0_f - dx, y0_f - dy)
            ) / (4.0 * h * h)
            exact_b = float(q2.bilin_xy[i, j])
            assert abs(mixed - exact_b) < 1e-7, f"Mismatch at ({i},{j}): {mixed} vs {exact_b}"

    # Verify GF(2) characteristic-2 inverse identity!
    lx2 = np.array([1, 0, 1, 0], dtype=int)
    ly2 = np.array([0, 1, 1, 0], dtype=int)
    b2 = np.outer(lx2, ly2) % 2
    g_gf2 = JetElement(1, lx2, ly2, b2)
    # In GF(2): (1 + n)^{-1} = 1 + n + n^2 mod 2
    n_gf2 = JetElement(0, lx2, ly2, b2)
    nsq_gf2 = n_gf2 * n_gf2
    nsq_gf2.bilin_xy %= 2
    # Wait: in GF(2), n^2 = 2 * lin_x (x) lin_y == 0 mod 2!! So (1 + n)^2 = 1 + 2n + n^2 = 1 mod 2!!
    prod_gf2 = g_gf2 * g_gf2
    assert prod_gf2.c0 % 2 == 1
    assert np.all(prod_gf2.lin_x % 2 == 0)
    assert np.all(prod_gf2.lin_y % 2 == 0)
    assert np.all(prod_gf2.bilin_xy % 2 == 0)
    print("  [PASS] Exact Fraction and characteristic-2 GF(2) Jet2 identities verified (in GF(2), (1+n)^{-1} = 1+n!).")


def test_tripod_curved_simplex() -> None:
    print("=== [Test 2] Tripod Curved-Simplex Lower Bound Across Square & Rectangular Regimes ===")
    # 1. Square n=1024, M=192 (so 3M = 576 = 24^2), B=8
    n, M, B = 1024, 192, 8
    lb, best_a = tripod_io_lower_bound([(n, n, n)], M, B, grid_res=80)
    exact_sym = (M / (2.0 * B)) * ((n * n / (3.0 * M)) ** (9.0 / 8.0))
    assert abs(lb - exact_sym) / exact_sym < 1e-6
    assert all(abs(ai - 0.375) < 1e-2 for ai in best_a)
    print(f"  [PASS] Square (n={n}, M={M}, B={B}): optimal tripod arms = {tuple(round(x,4) for x in best_a)}, Q >= {lb:,.1f} (exact formula {exact_sym:,.1f})")

    # 2. Degenerate One-Matrix-In-Cache regime: A=16, K=16 (AK = 256 <= 3M = 576!), C=4096
    A, K, C = 16, 16, 4096
    lb_rect, best_a_rect = tripod_io_lower_bound([(A, K, C)], M, B, grid_res=80)
    # AK <= 3M, and KC = CA > 3M, so a maximizing vertex has a1 = 0.
    expected_stream = (M / (2.0 * B)) * ((K * C) / (3.0 * M))  # = KC / (6B)
    assert abs(best_a_rect[0]) < 1e-9
    assert abs(lb_rect - expected_stream) / expected_stream < 1e-6
    print(f"  [PASS] One-matrix-in-cache (A={A}, K={K}, C={C}, AK <= 3M): a1={best_a_rect[0]:.4f} (automatic boundary collapse!), Q >= {lb_rect:,.1f}")

    # 3. With J scalar products Psi = J/(3M). The strict threshold
    # applies to the sum, even when every individual volume is tiny.
    for count in (1, M, 3 * M - 1, 3 * M, 3 * M + 1, 6 * M):
        bound, arms = tripod_io_lower_bound([(1, 1, 1)] * count, M, B)
        assert math.isclose(tripod_rate_D_star(*arms), 1.0)
        assert bound == (count / (6 * B) if count > 3 * M else 0.0)

    # 4. When all volumes are small the first volume can be largest.
    bound, arms = tripod_io_lower_bound([(16, 16, 1)], M, B)
    assert bound == 0.0 and arms == (1.0, 0.0, 0.0)

    # 5. Conflicting maximizing vertices force the grid path. The sum
    # is at most (16 + 16) / (3M) throughout the normalized surface.
    bound, arms = tripod_io_lower_bound([(4, 4, 1), (1, 4, 4)], M, B)
    assert bound == 0.0 and math.isclose(tripod_rate_D_star(*arms), 1.0)
    print("  [PASS] Normalized scalar batches, strict threshold and heterogeneous small volumes")


def test_epoch_adjoint_baur_strassen() -> None:
    print("=== [Test 3] Epoch-Wise External-Memory Baur-Strassen Adjoint (det & tr(S^{-1}) on SPD) ===")
    # Test on 4x4 SPD matrix S = I_4 + H (16 inputs, M=8, B=4 -> r_0 = 2 I/Os per epoch!)
    n = 4
    M, B = 8, 4  # Note n^2 = 16 > M = 8, so the matrix DOES NOT FIT IN CACHE!
    rng = np.random.default_rng(42)
    G = rng.normal(0.0, 0.12, size=(n, n))
    H = 0.5 * (G + G.T)
    S_mat = np.eye(n) + H
    eigvals = np.linalg.eigvalsh(S_mat)
    assert np.all(eigvals > 0.5), "S_mat is strictly SPD near I_4"

    # Build a multi-epoch external-memory program that loads blocks of S_mat into 2x2 Schur blocks:
    # S = [[S11, S12], [S21, S22]], each 2x2 (4 scalars = 1 disk block of size B=4!).
    # Block layout of row-major 4x4 matrix with B=4:
    # Blk 0: [S00, S01, S02, S03]
    # Blk 1: [S10, S11, S12, S13]
    # Blk 2: [S20, S21, S22, S23]
    # Blk 3: [S30, S31, S32, S33]
    # Using ONLY M=8 cache registers and r_0 = 2 I/Os per epoch:
    prog_det = EpochCheckpointedProgram(M=M, B=B, n_inputs=16, output_block=10, output_offset=0)

    # Epoch 1 (2 reads): Read Blk 0 & Blk 1 into cache; store S11 (4 scalars) and S12 (4 scalars) in cache[0..7]!
    def ep1_fn(u):
        # u[0..7] old cache, u[8..11] Blk 0, u[12..15] Blk 1
        r0, r1 = u[8:12], u[12:16]
        s11 = np.array([r0[0], r0[1], r1[0], r1[1]])
        s12 = np.array([r0[2], r0[3], r1[2], r1[3]])
        new_c = np.concatenate([s11, s12])
        return new_c, np.zeros(0, dtype=u.dtype)

    prog_det.add_epoch(reads=[(0, (0, 1, 2, 3)), (1, (4, 5, 6, 7))], writes=[], forward_fn=ep1_fn)

    # Epoch 2 (2 writes): In cache, invert 2x2 S11 (unbounded rational ops in cache!), compute det(S11),
    # and write Blk 6 = S11^{-1} S12 (4 scalars) and Blk 7 = [det(S11), tr(S11^{-1}), 0, 0]; keep S12 in cache[0..3] and S11^{-1} in cache[4..7]!
    def inv2x2(m4):
        a, b, c, d = m4[0], m4[1], m4[2], m4[3]
        det = a * d - b * c
        inv = np.array([d / det, -b / det, -c / det, a / det])
        return det, inv

    def mat2x2_mul(x4, y4):
        return np.array([
            x4[0] * y4[0] + x4[1] * y4[2],
            x4[0] * y4[1] + x4[1] * y4[3],
            x4[2] * y4[0] + x4[3] * y4[2],
            x4[2] * y4[1] + x4[3] * y4[3],
        ])

    def ep2_fn(u):
        s11, s12 = u[0:4], u[4:8]
        det11, inv11 = inv2x2(s11)
        w1 = mat2x2_mul(inv11, s12)  # S11^{-1} S12
        z = det11 - det11
        w2 = np.array([det11, inv11[0] + inv11[3], z, z])
        new_c = np.concatenate([s12, inv11])
        return new_c, np.concatenate([w1, w2])

    prog_det.add_epoch(reads=[], writes=[(6, (0, 1, 2, 3)), (7, (4, 5, 6, 7))], forward_fn=ep2_fn)

    # Epoch 3 (2 reads): Read Blk 2 & Blk 3; keep S21 in cache[0..3], S22 in cache[4..7]
    def ep3_fn(u):
        r2, r3 = u[8:12], u[12:16]
        s21 = np.array([r2[0], r2[1], r3[0], r3[1]])
        s22 = np.array([r2[2], r2[3], r3[2], r3[3]])
        return np.concatenate([s21, s22]), np.zeros(0, dtype=u.dtype)

    prog_det.add_epoch(reads=[(2, (0, 1, 2, 3)), (3, (4, 5, 6, 7))], writes=[], forward_fn=ep3_fn)

    # Epoch 4 (1 read, 1 write): Read Blk 6 (S11^{-1} S12); compute Schur complement Sc = S22 - S21 (S11^{-1} S12)
    # and det(Sc); keep det(Sc) in cache[0], tr(Sc^{-1}) in cache[1], write Sc^{-1} to Blk 8!
    def ep4_fn(u):
        s21, s22 = u[0:4], u[4:8]
        inv11_s12 = u[8:12]
        sc = s22 - mat2x2_mul(s21, inv11_s12)
        det_sc, inv_sc = inv2x2(sc)
        z = det_sc - det_sc
        new_c = np.array([det_sc, z, z, z, z, z, z, z])
        return new_c, inv_sc

    prog_det.add_epoch(reads=[(6, (0, 1, 2, 3))], writes=[(8, (0, 1, 2, 3))], forward_fn=ep4_fn)

    # Epoch 5 (1 read, 1 write): Read Blk 7 ([det(S11), ...]); multiply det(S) = det(S11) * det(Sc) and write Blk 10!
    def ep5_fn(u):
        det_sc = u[0]
        det11 = u[8]
        det_total = det11 * det_sc
        z = det_total - det_total
        out_blk = np.array([det_total, z, z, z])
        return u[0:8].copy(), out_blk

    prog_det.add_epoch(reads=[(7, (0, 1, 2, 3))], writes=[(10, (0, 1, 2, 3))], forward_fn=ep5_fn)

    f_val, grad_s, fwd_ios, adj_ios = prog_det.run_forward_and_adjoint(S_mat.reshape(-1))
    exact_det = float(np.linalg.det(S_mat))
    exact_grad = (exact_det * np.linalg.inv(S_mat).T).reshape(-1)

    assert abs(f_val - exact_det) < 1e-13
    max_grad_err = float(np.max(np.abs(grad_s - exact_grad)))
    assert max_grad_err < 1e-12, f"Adjoint gradient error: {max_grad_err}"
    print(f"  [PASS] Epoch-wise External-Memory Baur-Strassen on 4x4 SPD (M={M} < n^2=16, B={B}):")
    print(f"         det(S) = {f_val:.12f} (err {abs(f_val-exact_det):.1e}), max |grad - det(S) S^-T| = {max_grad_err:.1e}")
    print(f"         Forward I/Os = {fwd_ios}, Full Forward+Backward Adjoint I/Os on 6M cache = {adj_ios} (ratio {adj_ios/fwd_ios:.2f}x)")


def test_simultaneous_spectral_repair_wht() -> None:
    print("=== [Test 4] Exact Full-Rate Hermite Simultaneous Spectral Repair over F_65537 ===")
    MOD = SimultaneousSpectralRepairWHT.MOD
    for m, hw in [(8, 2), (10, 3), (12, 4), (14, 5)]:
        N = 64
        W = 1 << m
        rng = np.random.default_rng(2026 + m)
        masks = [((j * 7 + 3) % (N - 1)) + 1 for j in range(m)]
        X = rng.integers(0, MOD, size=(W, N), dtype=np.int64)
        queries = [lambda V, mk=mk: V[:, np.arange(N) ^ mk] for mk in masks]
        freq_exps = np.array([[bin(nu & mk).count("1") & 1 for nu in range(N)] for mk in masks], dtype=int)
        Y_true = X.copy()
        for q_op in queries:
            Y_true = q_op(Y_true)

        repair_engine = SimultaneousSpectralRepairWHT(m=m, half_window=hw)
        Y_rep, stats = repair_engine.apply(X, queries, freq_exps)
        mismatches = int(np.sum(Y_rep != Y_true))
        assert mismatches == 0, f"Found {mismatches} mismatches for m={m}"
        wht_saving = (2 * W) / max(1, stats["actual_wht_row_transforms"])
        print(
            f"  [PASS] m={m:2d} (W={W:5d} rows): D={stats['single_P_stages_D']:2d} (< m={m:2d}), "
            f"s_exc={stats['s_exc']:3d}, actual row WHTs = {stats['actual_wht_row_transforms']:4d} vs 2W={2*W:5d} "
            f"({wht_saving:5.1f}x reduction!), EXACT mismatches = {mismatches}"
        )


def test_external_transpose_and_cache_oblivious_matmul() -> None:
    print("=== [Test 5] External-Memory Radix Transpose & Cache-Oblivious Strassen MatMul ===")
    # 1. External-memory radix transpose
    M, B = 64, 4  # Tall cache: M = 64 >= 4 * B^2 = 64
    for S in [16, 32, 64]:
        vm = ExternalMemoryMachine(M=M, B=B, zero_val=0)
        mat = np.arange(S * S, dtype=int).reshape(S, S)
        vm.flash_disk_array(0, mat.reshape(-1).tolist())
        ios = external_radix_transpose(vm, start_block=0, S=S)
        out = np.array(vm.inspect_disk_array(0, S * S), dtype=int).reshape(S, S)
        assert np.array_equal(out, mat.T), f"Transpose mismatch at S={S}"
        print(f"  [PASS] External transpose S={S:2d} (N={S*S:4d}, M={M}, B={B}): exact match, total block I/Os = {ios:4d} ({ios/(S*S/B):.2f} x N/B)")

    # 2. Cache-oblivious Strassen matrix multiplication across multiple (n, M, B) hierarchies
    rng = np.random.default_rng(99)
    for n in [16, 32, 64]:
        for M_co, B_co in [(48, 4), (192, 4), (192, 8)]:
            # Base tile side where 3 * s^2 <= M_co: s = 4 (3*16=48) or s = 8 (3*64=192)
            base_side = 4 if M_co < 192 else 8
            vm = ExternalMemoryMachine(M=M_co, B=B_co, zero_val=0.0)
            A = rng.normal(0.0, 1.0, size=(n, n))
            Bm = rng.normal(0.0, 1.0, size=(n, n))
            A_z = to_z_order(A, base_side)
            B_z = to_z_order(Bm, base_side)
            q_total = (n * n) // B_co
            vm.flash_disk_array(0, A_z.tolist())
            vm.flash_disk_array(q_total, B_z.tolist())
            vm.reset_counters()
            cache_oblivious_strassen_matmul(
                vm, blk_A=0, blk_B=q_total, blk_C=2 * q_total, n=n, scratch_blk=3 * q_total
            )
            C_z = np.array(vm.inspect_disk_array(2 * q_total, n * n), dtype=float)
            C_out = from_z_order(C_z, n, base_side)
            err = float(np.max(np.abs(C_out - (A @ Bm))))
            assert err < 1e-11, f"MatMul error at n={n}: {err}"
            print(
                f"  [PASS] Cache-Oblivious MatMul n={n:2d} (M={M_co:3d}, B={B_co}): "
                f"max_err={err:.1e}, block I/Os = {vm.total_ios:6d}"
            )


if __name__ == "__main__":
    test_jet2_algebra_homomorphism()
    test_tripod_curved_simplex()
    test_epoch_adjoint_baur_strassen()
    test_simultaneous_spectral_repair_wht()
    test_external_transpose_and_cache_oblivious_matmul()
    print("\nALL 5 VERIFICATION SUITES PASSED WITH ZERO ERRORS.")

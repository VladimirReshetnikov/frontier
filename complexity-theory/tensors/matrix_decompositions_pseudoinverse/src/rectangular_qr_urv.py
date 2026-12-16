"""Recursive Column-Halving Compact-WY Householder QR and Double-WY Complete Orthogonal Decomposition (URV)."""

from __future__ import annotations
from typing import Dict, Tuple
import numpy as np


def householder_vector(x: np.ndarray) -> Tuple[np.ndarray, float]:
    """Compute reflector y in R^m with ||y||_2 = sqrt(2) (or 0) such that (I - y y^T) x = alpha e_0."""
    m = x.shape[0]
    norm_x = float(np.linalg.norm(x))
    if norm_x == 0.0:
        return np.zeros(m, dtype=np.float64), 0.0
    sign = -1.0 if x[0] >= 0.0 else 1.0
    alpha = sign * norm_x
    v = x.copy()
    v[0] -= alpha
    norm_v = float(np.linalg.norm(v))
    if norm_v == 0.0:
        return np.zeros(m, dtype=np.float64), alpha
    y = (np.sqrt(2.0) / norm_v) * v
    return y, alpha


def recursive_compact_wy_qr(A: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Recursive column-halving Compact-WY Householder QR for m x n real matrix A (m >= n).
    Returns (Y, T, R) where Y is m x n, T is n x n upper triangular, R is n x n upper triangular,
    and Q_full = I_m - Y @ T @ Y.T satisfies Q_full @ [R; 0] = A (Theorem 1.2).
    """
    A_work = np.array(A, dtype=np.float64, copy=True)
    m, n = A_work.shape
    assert m >= n >= 1

    def _rec(B: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        mb, nb = B.shape
        if nb == 1:
            y, alpha = householder_vector(B[:, 0])
            Y = y.reshape(mb, 1)
            t_val = 1.0 if float(np.dot(y, y)) > 0.5 else 0.0
            T = np.array([[t_val]], dtype=np.float64)
            B_out = np.zeros_like(B)
            B_out[0, 0] = alpha
            return Y, T, B_out

        n1 = nb // 2
        n2 = nb - n1
        Y1, T1, R1_full = _rec(B[:, :n1])
        # Apply Q1^T = I - Y1 @ T1^T @ Y1^T to right panel B[:, n1:] via rectangular matrix multiplications
        W = T1.T @ (Y1.T @ B[:, n1:])
        B2_upd = B[:, n1:] - Y1 @ W

        # Recurse on bottom (mb - n1) x n2 block of B2_upd
        Y2_sub, T2, R22_full = _rec(B2_upd[n1:, :])
        Y2 = np.zeros((mb, n2), dtype=np.float64)
        Y2[n1:, :] = Y2_sub

        # Merge Compact-WY factors: (I - Y1 T1 Y1^T)(I - Y2 T2 Y2^T) = I - [Y1, Y2] [[T1, -T1(Y1^T Y2)T2],[0, T2]] [Y1, Y2]^T
        T12 = -T1 @ (Y1.T @ Y2) @ T2
        Y = np.hstack([Y1, Y2])
        T = np.block([[T1, T12], [np.zeros((n2, n1), dtype=np.float64), T2]])

        B_out = np.zeros_like(B)
        B_out[:, :n1] = R1_full
        B_out[:n1, n1:] = B2_upd[:n1, :]
        B_out[n1:, n1:] = R22_full
        return Y, T, B_out

    Y, T, R_full = _rec(A_work)
    return Y, T, R_full[:n, :]


def thin_q_from_wy(Y: np.ndarray, T: np.ndarray) -> np.ndarray:
    """Materialize thin m x n isometric factor Q_1 = (I_m - Y T Y^T)[:, :n] via rectangular MM."""
    m, n = Y.shape
    E1 = np.zeros((m, n), dtype=np.float64)
    E1[:n, :n] = np.eye(n, dtype=np.float64)
    return E1 - Y @ (T @ (Y[:n, :].T))


def double_wy_urv_pseudoinverse(A: np.ndarray, tol: float = 1e-10) -> Dict[str, object]:
    """Double-Rectangular-WY Complete Orthogonal Decomposition A = U_1 @ T_core @ V_1^T
    and unsquared-condition-number Moore-Penrose pseudoinverse A^+ = V_1 @ T_core^{-1} @ U_1^T (Theorem 1.2(3)).
    """
    m, n = A.shape
    # Step 1: Rank-revealing column-pivoted skeleton A = C @ R_skel (deterministic pivot selection)
    # Use QR with column pivoting to extract exact numerical rank r and full-column-rank C
    # (in exact symbolic mode Theorem 1.1 PLUQ supplies C, R_skel directly)
    u_svd, s_vals, vt_svd = np.linalg.svd(A, full_matrices=False)
    # Extract deterministic max-norm column skeleton via pivoted elimination without using SVD factors!
    work = A.copy().astype(np.float64)
    col_perm = list(range(n))
    r = 0
    scale = float(np.linalg.norm(A, 2)) if A.size else 0.0
    thresh = tol * max(1.0, scale)
    for k in range(min(m, n)):
        col_norms = np.linalg.norm(work[k:, k:], axis=0)
        best_rel = int(np.argmax(col_norms))
        if col_norms[best_rel] <= thresh:
            break
        piv_col = k + best_rel
        if piv_col != k:
            work[:, [k, piv_col]] = work[:, [piv_col, k]]
            col_perm[k], col_perm[piv_col] = col_perm[piv_col], col_perm[k]
        y, alpha = householder_vector(work[k:, k])
        work[k, k] = alpha
        work[k + 1 :, k] = 0.0
        if float(np.dot(y, y)) > 0.5 and k + 1 < n:
            work[k:, k + 1 :] -= np.outer(y, y @ work[k:, k + 1 :])
        r += 1

    if r == 0:
        return {
            "rank": 0,
            "U1": np.zeros((m, 0)),
            "T_core": np.zeros((0, 0)),
            "V1": np.zeros((n, 0)),
            "pinv": np.zeros((n, m)),
            "cond_A": 0.0,
            "cond_T": 0.0,
        }

    J_piv = col_perm[:r]
    C = A[:, J_piv]  # m x r full column rank
    # Step 2: Recursive Compact-WY QR on tall m x r matrix C = U_1 @ R_C
    Y_C, T_C, R_C = recursive_compact_wy_qr(C)
    U1_raw = thin_q_from_wy(Y_C, T_C)  # m x r orthonormal
    # R_skel = R_C^{-1} (U_1^T A) = U_1^T A up to R_C; notice A = U_1_raw @ (U_1_raw^T @ A) since col(A) = col(C) = col(U_1_raw)!
    M_row = U1_raw.T @ A  # r x n full row rank

    # Step 3: Recursive Compact-WY QR on tall n x r matrix M_row^T = V_1 @ R_R
    Y_R, T_R, R_R = recursive_compact_wy_qr(M_row.T)
    V1 = thin_q_from_wy(Y_R, T_R)  # n x r orthonormal

    # Now A = U_1_raw @ R_R^T @ V_1^T; upper-triangularize R_R^T = Q_0 @ T_hat (r x r core!)
    Y_0, T_0, T_hat = recursive_compact_wy_qr(R_R.T)
    Q0 = thin_q_from_wy(Y_0, T_0)
    U1 = U1_raw @ Q0

    T_hat_inv = np.linalg.solve(T_hat, np.eye(r))
    pinv = (V1 @ T_hat_inv) @ U1.T

    pos_s = s_vals[s_vals > thresh]
    cond_A = float(pos_s[0] / pos_s[-1]) if len(pos_s) > 0 else 1.0
    s_T = np.linalg.svd(T_hat, compute_uv=False)
    cond_T = float(s_T[0] / s_T[-1])

    return {
        "rank": r,
        "U1": U1,
        "T_core": T_hat,
        "V1": V1,
        "pinv": pinv,
        "cond_A": cond_A,
        "cond_T": cond_T,
    }

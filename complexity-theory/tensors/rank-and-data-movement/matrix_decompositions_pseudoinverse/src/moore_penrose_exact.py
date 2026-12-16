"""Exact Rational Double-Gram Moore-Penrose Pseudoinversion, Constant-Rank Lower-Bound Gadget Jets, and F_p Isotropic Dichotomy."""

from __future__ import annotations
from fractions import Fraction
from typing import Dict, List, Optional, Tuple
from .rank_profile_pluq import mat_mul_mod, submat, inv_mod, quadtree_rank_profile_pivots


FracMat = List[List[Fraction]]


def to_frac_mat(A: List[List[int | Fraction]]) -> FracMat:
    return [[Fraction(x) for x in row] for row in A]


def frac_transpose(A: FracMat) -> FracMat:
    if not A or not A[0]:
        return [[] for _ in range(len(A[0]) if A else 0)]
    return [[A[i][j] for i in range(len(A))] for j in range(len(A[0]))]


def frac_matmul(A: FracMat, B: FracMat) -> FracMat:
    m = len(A)
    if m == 0:
        return []
    k = len(B)
    n = len(B[0]) if k > 0 else 0
    C = [[Fraction(0) for _ in range(n)] for _ in range(m)]
    for i in range(m):
        for t in range(k):
            a = A[i][t]
            if a != 0:
                for j in range(n):
                    C[i][j] += a * B[t][j]
    return C


def frac_inv(M: FracMat) -> FracMat:
    r = len(M)
    if r == 0:
        return []
    aug = [M[i][:] + [Fraction(1 if i == j else 0) for j in range(r)] for i in range(r)]
    for col in range(r):
        piv = next((row for row in range(col, r) if aug[row][col] != 0), None)
        if piv is None:
            raise ValueError("Singular rational matrix")
        aug[col], aug[piv] = aug[piv], aug[col]
        pv = aug[col][col]
        aug[col] = [x / pv for x in aug[col]]
        for row in range(r):
            if row != col and aug[row][col] != 0:
                f = aug[row][col]
                aug[row] = [aug[row][c] - f * aug[col][c] for c in range(2 * r)]
    return [row[r:] for row in aug]


def frac_rank_profile_pivots(A: FracMat) -> List[Tuple[int, int]]:
    m = len(A)
    n = len(A[0]) if m > 0 else 0
    M = [row[:] for row in A]
    pivs: List[Tuple[int, int]] = []
    for i in range(m):
        j0 = next((j for j in range(n) if M[i][j] != 0), None)
        if j0 is not None:
            pivs.append((i, j0))
            pv = M[i][j0]
            for i2 in range(i + 1, m):
                if M[i2][j0] != 0:
                    f = M[i2][j0] / pv
                    for c in range(j0, n):
                        M[i2][c] -= f * M[i][c]
    return pivs


def exact_rational_moore_penrose(A_in: List[List[int | Fraction]]) -> Dict[str, object]:
    """Exact rational Moore-Penrose pseudoinverse via pivot-skeleton double-Gram identity:
    A^+ = R_0^T (R_0 R_0^T)^{-1} A_{I_0, J_0} (C_0^T C_0)^{-1} C_0^T (Theorem 1.3 & Lemma 6.1).
    """
    A = to_frac_mat(A_in)
    m = len(A)
    n = len(A[0]) if m > 0 else 0
    pivs = frac_rank_profile_pivots(A)
    r = len(pivs)
    if r == 0:
        return {
            "rank": 0,
            "I0": [],
            "J0": [],
            "pinv": [[Fraction(0) for _ in range(m)] for _ in range(n)],
        }
    I0 = sorted(i for i, _ in pivs)
    J0 = sorted(j for _, j in pivs)
    C0 = [[A[i][j] for j in J0] for i in range(m)]
    R0 = [[A[i][j] for j in range(n)] for i in I0]
    U0 = [[A[i][j] for j in J0] for i in I0]

    C0T = frac_transpose(C0)
    R0T = frac_transpose(R0)
    GC_inv = frac_inv(frac_matmul(C0T, C0))
    GR_inv = frac_inv(frac_matmul(R0, R0T))

    core = frac_matmul(GR_inv, frac_matmul(U0, GC_inv))
    pinv = frac_matmul(R0T, frac_matmul(core, C0T))
    return {"rank": r, "I0": I0, "J0": J0, "pinv": pinv}


def verify_penrose_axioms_rational(A_in: List[List[int | Fraction]], X: FracMat) -> bool:
    A = to_frac_mat(A_in)
    AX = frac_matmul(A, X)
    XA = frac_matmul(X, A)
    AXA = frac_matmul(AX, A)
    XAX = frac_matmul(XA, X)
    return AXA == A and XAX == X and frac_transpose(AX) == AX and frac_transpose(XA) == XA


def constant_rank_gadget_jet_exact(
    U_in: List[List[int]], V_in: List[List[int]], eta: Fraction = Fraction(1, 3)
) -> Tuple[FracMat, FracMat]:
    """Verify the exact mixed second differential d^2/(ds dt)|_{s=t=0} [A_eta(s U, t V)^+]_{3,3} = -eta (U V)^T
    using exact 4-point rational finite-difference / polynomial interpolation in (s, t) because
    det(C^T C) and det(R R^T) are pure functions of s^2 and t^2 respectively!
    Wait: in A_eta(s U, t V), (C(s U)^T C(s U))^{-1} C(s U)^T is odd in s (linear + O(s^3)), and
    R(t V)^T (R(t V) R(t V)^T)^{-1} is odd in t (linear + O(t^3))!
    Checking exact symbolic derivative at s=0, t=0 via rational Taylor expansion modulo (s^2, t^2)!
    """
    U = to_frac_mat(U_in)  # M x R
    V = to_frac_mat(V_in)  # R x K
    M = len(U)
    R = len(U[0])
    K = len(V[0])

    # Build A_eta(s U, t V) at s_val, t_val and evaluate exact rational pseudoinverse at 4 rational step sizes
    # to verify convergence and exact closed-form first-order jet modulo (s^2, t^2):
    # Specifically, since [A_eta(s U, t V)^+]_{3,3} = s * t * G(s^2, t^2),
    # G(0, 0) can be extracted EXACTLY from G(s1^2, 0), etc., OR by evaluating at two distinct s^2 and t^2,
    # AND directly via exact dual-ring Q[s, t] / (s^2, t^2) matrix inversion!
    # Let's implement exact dual-ring Q[s, t] / (s^2, t^2) arithmetic (each element is a0 + a_s s + a_t t + a_st s t)!
    def d_zero():
        return (Fraction(0), Fraction(0), Fraction(0), Fraction(0))

    def d_const(c: Fraction):
        return (Fraction(c), Fraction(0), Fraction(0), Fraction(0))

    def d_add(x, y):
        return (x[0] + y[0], x[1] + y[1], x[2] + y[2], x[3] + y[3])

    def d_sub(x, y):
        return (x[0] - y[0], x[1] - y[1], x[2] - y[2], x[3] - y[3])

    def d_mul(x, y):
        # (x0 + x1 s + x2 t + x3 st)(y0 + y1 s + y2 t + y3 st) mod (s^2, t^2)
        return (
            x[0] * y[0],
            x[0] * y[1] + x[1] * y[0],
            x[0] * y[2] + x[2] * y[0],
            x[0] * y[3] + x[1] * y[2] + x[2] * y[1] + x[3] * y[0],
        )

    def d_inv_scalar(x):
        # 1 / (x0 + d) = 1/x0 - d/x0^2 + d^2/x0^3 where d = x1 s + x2 t + x3 st, d^2 = 2 x1 x2 st
        x0 = x[0]
        assert x0 != 0
        inv0 = Fraction(1) / x0
        inv02 = inv0 * inv0
        inv03 = inv02 * inv0
        return (
            inv0,
            -x[1] * inv02,
            -x[2] * inv02,
            -x[3] * inv02 + Fraction(2) * x[1] * x[2] * inv03,
        )

    def d_matmul(A_d, B_d):
        rA, cA, cB = len(A_d), len(B_d), len(B_d[0])
        out = [[d_zero() for _ in range(cB)] for _ in range(rA)]
        for i in range(rA):
            for k in range(cA):
                if A_d[i][k] != d_zero():
                    for j in range(cB):
                        if B_d[k][j] != d_zero():
                            out[i][j] = d_add(out[i][j], d_mul(A_d[i][k], B_d[k][j]))
        return out

    def d_transpose(A_d):
        return [[A_d[i][j] for i in range(len(A_d))] for j in range(len(A_d[0]))]

    def d_inv_mat(M_d):
        n_d = len(M_d)
        aug = [M_d[i][:] + [d_const(Fraction(1 if i == j else 0)) for j in range(n_d)] for i in range(n_d)]
        for col in range(n_d):
            piv = next(row for row in range(col, n_d) if aug[row][col][0] != 0)
            aug[col], aug[piv] = aug[piv], aug[col]
            pv_inv = d_inv_scalar(aug[col][col])
            aug[col] = [d_mul(x, pv_inv) for x in aug[col]]
            for row in range(n_d):
                if row != col and aug[row][col] != d_zero():
                    f = aug[row][col]
                    aug[row] = [d_sub(aug[row][c], d_mul(f, aug[col][c])) for c in range(2 * n_d)]
        return [row[n_d:] for row in aug]

    # Construct A_eta(s U, t V) directly from its affine-linear definition (NOT from C*R, to verify A_eta = C*R too!):
    m_tot = 2 * R + M
    n_tot = 2 * R + K
    A_d = [[d_zero() for _ in range(n_tot)] for _ in range(m_tot)]
    for i in range(R):
        A_d[i][i] = d_const(Fraction(1))
        A_d[i][R + i] = d_const(eta)
        A_d[R + i][R + i] = d_const(Fraction(1))
    for i in range(R):
        for j in range(K):
            # t * V[i][j]
            A_d[R + i][2 * R + j] = (Fraction(0), Fraction(0), V[i][j], Fraction(0))
    for i in range(M):
        for j in range(R):
            # s * U[i][j] in block (3,1) and eta * s * U[i][j] in block (3,2)
            A_d[2 * R + i][j] = (Fraction(0), U[i][j], Fraction(0), Fraction(0))
            A_d[2 * R + i][R + j] = (Fraction(0), eta * U[i][j], Fraction(0), Fraction(0))

    # Extract first 2R columns C0 and first 2R rows R0 (since A_d[:2R, :2R] is invertible upper-triangular!)
    C0_d = [row[: 2 * R] for row in A_d]
    R0_d = [row[:] for row in A_d[: 2 * R]]
    U0_d = [row[: 2 * R] for row in A_d[: 2 * R]]

    # Verify A_d == C0_d @ U0_d^{-1} @ R0_d in Q[s,t]/(s^2, t^2) (constant rank 2R!)
    recon_d = d_matmul(C0_d, d_matmul(d_inv_mat(U0_d), R0_d))
    assert recon_d == A_d, "Gadget A_eta must have exact rank 2R identically!"

    C0T_d = d_transpose(C0_d)
    R0T_d = d_transpose(R0_d)
    GC_inv_d = d_inv_mat(d_matmul(C0T_d, C0_d))
    GR_inv_d = d_inv_mat(d_matmul(R0_d, R0T_d))
    pinv_d = d_matmul(R0T_d, d_matmul(GR_inv_d, d_matmul(U0_d, d_matmul(GC_inv_d, C0T_d))))

    # Extract coefficient of (s * t) in block (3, 3) (rows 2R..2R+K, cols 2R..2R+M)
    jet_st = [[pinv_d[2 * R + i][2 * R + j][3] for j in range(M)] for i in range(K)]
    expected = [[-eta * x for x in row] for row in frac_transpose(frac_matmul(U, V))]
    return jet_st, expected


def moore_penrose_mod_p(A: List[List[int]], p: int) -> Tuple[bool, Optional[List[List[int]]]]:
    """Theorem 1.3(3): Exact Moore-Penrose existence test and solver over F_p (with standard transpose involution).
    Returns (exists, A_plus_or_None). A^+ exists iff rank(C_0^T C_0) = r = rank(R_0 R_0^T) over F_p.
    """
    m = len(A)
    n = len(A[0]) if m > 0 else 0
    pivs = quadtree_rank_profile_pivots(A, p)
    r = len(pivs)
    if r == 0:
        return True, [[0] * m for _ in range(n)]

    I0 = sorted(i for i, _ in pivs)
    J0 = sorted(j for _, j in pivs)
    C0 = submat(A, list(range(m)), J0)
    R0 = submat(A, I0, list(range(n)))
    U0 = submat(A, I0, J0)

    C0T = [[C0[i][j] for i in range(m)] for j in range(r)]
    R0T = [[R0[i][j] for i in range(r)] for j in range(n)]

    GC = mat_mul_mod(C0T, C0, p)
    GR = mat_mul_mod(R0, R0T, p)
    if len(quadtree_rank_profile_pivots(GC, p)) < r or len(quadtree_rank_profile_pivots(GR, p)) < r:
        return False, None

    GC_inv = inv_mod(GC, p)
    GR_inv = inv_mod(GR, p)
    core = mat_mul_mod(GR_inv, mat_mul_mod(U0, GC_inv, p), p)
    pinv = mat_mul_mod(R0T, mat_mul_mod(core, C0T, p), p)
    return True, pinv

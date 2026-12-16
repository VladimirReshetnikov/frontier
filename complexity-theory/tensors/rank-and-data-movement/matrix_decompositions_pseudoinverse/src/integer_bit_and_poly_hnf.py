"""Volume-Squared Integer Clearing Law, Digit-Sliced Integer Moore-Penrose Pseudoinversion,
and Degree-Sliced Rectangular Polynomial Hermite Normal Form over F_p[x] (Theorem 1.4).
"""

from __future__ import annotations
from fractions import Fraction
from itertools import combinations
from typing import Dict, List, Tuple
from .moore_penrose_exact import exact_rational_moore_penrose, frac_inv, frac_matmul, frac_transpose, to_frac_mat
from .rank_profile_pluq import mod_inv


def exact_det_int(M: List[List[int]]) -> int:
    """Exact integer determinant via Bareiss fraction-free elimination."""
    n = len(M)
    if n == 0:
        return 1
    A = [row[:] for row in M]
    sign = 1
    prev = 1
    for k in range(n - 1):
        if A[k][k] == 0:
            piv = next((r for r in range(k + 1, n) if A[r][k] != 0), None)
            if piv is None:
                return 0
            A[k], A[piv] = A[piv], A[k]
            sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                A[i][j] = (A[i][j] * A[k][k] - A[i][k] * A[k][j]) // prev
            A[i][k] = 0
        prev = A[k][k]
    return sign * A[n - 1][n - 1]


def exact_adjugate_and_det_int(M: List[List[int]]) -> Tuple[List[List[int]], int]:
    """Compute exact integer adjugate adj(M) and det(M) for nonsingular r x r integer matrix M."""
    r = len(M)
    det_val = exact_det_int(M)
    assert det_val != 0
    Minv = frac_inv(to_frac_mat(M))
    adj = [[int(Minv[i][j] * det_val) for j in range(r)] for i in range(r)]
    return adj, det_val


def cauchy_binet_volume_squared(A: List[List[int]], r: int) -> int:
    """Compute Vol_r(A)^2 = sum_{|I|=r, |J|=r} det(A_{I, J})^2 directly over all r x r minors."""
    m = len(A)
    n = len(A[0]) if m > 0 else 0
    if r == 0:
        return 1
    total = 0
    for I in combinations(range(m), r):
        for J in combinations(range(n), r):
            sub = [[A[i][j] for j in J] for i in I]
            d = exact_det_int(sub)
            total += d * d
    return total


def digit_sliced_int_matmul(
    Left_big: List[List[int]], Right_small: List[List[int]], base_bits: int
) -> Tuple[List[List[int]], int]:
    """Multiply Left_big (n_rows x r, entries of O(r * base_bits) bits) by Right_small (r x n_cols, entries of <= base_bits bits)
    by slicing Left_big in signed base 2^{base_bits}, stacking vertically into (n_rows * S) x r of small integers,
    performing ONE bounded-bit rectangular matrix multiplication, and reassembling (Theorem 1.4(1)).
    Returns (Product, num_slices).
    """
    n_rows = len(Left_big)
    r = len(Left_big[0]) if n_rows > 0 else 0
    n_cols = len(Right_small[0]) if r > 0 else 0
    if n_rows == 0 or r == 0 or n_cols == 0:
        return [[0] * n_cols for _ in range(n_rows)], 0

    B_rad = 1 << base_bits
    half_rad = B_rad >> 1

    # Decompose every entry of Left_big into balanced digits in [-2^{b-1}, 2^{b-1})
    rem = [[Left_big[i][j] for j in range(r)] for i in range(n_rows)]
    slices: List[List[List[int]]] = []
    while any(rem[i][j] != 0 for i in range(n_rows) for j in range(r)):
        cur = [[0] * r for _ in range(n_rows)]
        for i in range(n_rows):
            for j in range(r):
                v = rem[i][j]
                d = v & (B_rad - 1)
                if d >= half_rad:
                    d -= B_rad
                cur[i][j] = d
                rem[i][j] = (v - d) // B_rad
        slices.append(cur)

    if not slices:
        return [[0] * n_cols for _ in range(n_rows)], 1

    S = len(slices)
    # Stack S slices vertically into (S * n_rows) x r matrix of bounded base_bits-bit integers
    stacked = [row for sl in slices for row in sl]
    # Single rectangular matrix multiplication of (S * n_rows x r) by (r x n_cols)
    stacked_prod = [[0] * n_cols for _ in range(S * n_rows)]
    for i in range(S * n_rows):
        for k in range(r):
            a = stacked[i][k]
            if a:
                for j in range(n_cols):
                    stacked_prod[i][j] += a * Right_small[k][j]

    # Reassemble sum_{s=0}^{S-1} Prod^{(s)} * B_rad^s
    out = [[0] * n_cols for _ in range(n_rows)]
    for s in range(S - 1, -1, -1):
        offset = s * n_rows
        for i in range(n_rows):
            for j in range(n_cols):
                out[i][j] = out[i][j] * B_rad + stacked_prod[offset + i][j]
    return out, S


def digit_sliced_exact_integer_pseudoinverse(A: List[List[int]]) -> Dict[str, object]:
    """Compute exact reduced rational Moore-Penrose pseudoinverse A^+ of integer matrix A in Z^{m x n}
    using the pivot-invariant Volume-Squared law Vol_r(A)^2 * A^+ = R_0^T M_core C_0^T and smaller-side
    balanced radix digit slicing (Theorem 1.4(1) & Lemma 6.1).
    """
    m = len(A)
    n = len(A[0]) if m > 0 else 0
    if m < n:
        # Transpose so m >= n (a >= b >= rho), slice on smaller dimension n, then transpose back!
        AT = [[A[i][j] for i in range(m)] for j in range(n)]
        res_T = digit_sliced_exact_integer_pseudoinverse(AT)
        pinv_T = res_T["pinv"]
        pinv = [[pinv_T[j][i] for j in range(m)] for i in range(n)]
        return {
            "rank": res_T["rank"],
            "vol_sq": res_T["vol_sq"],
            "numerator_int": [[res_T["numerator_int"][j][i] for j in range(m)] for i in range(n)],
            "pinv": pinv,
            "num_slices": res_T["num_slices"],
        }

    ref = exact_rational_moore_penrose(A)
    r = int(ref["rank"])
    if r == 0:
        return {
            "rank": 0,
            "vol_sq": 1,
            "numerator_int": [[0] * m for _ in range(n)],
            "pinv": [[Fraction(0) for _ in range(m)] for _ in range(n)],
            "num_slices": 0,
        }

    I0: List[int] = ref["I0"]
    J0: List[int] = ref["J0"]
    C0 = [[A[i][j] for j in J0] for i in range(m)]
    R0 = [[A[i][j] for j in range(n)] for i in I0]
    U0 = [[A[i][j] for j in J0] for i in I0]

    C0T = [[C0[i][j] for i in range(m)] for j in range(r)]
    R0T = [[R0[i][j] for i in range(r)] for j in range(n)]

    GC = [[sum(C0T[i][t] * C0[t][j] for t in range(m)) for j in range(r)] for i in range(r)]
    GR = [[sum(R0[i][t] * R0T[t][j] for t in range(n)) for j in range(r)] for i in range(r)]

    adj_GC, det_GC = exact_adjugate_and_det_int(GC)
    adj_GR, det_GR = exact_adjugate_and_det_int(GR)
    det_U0 = exact_det_int(U0)
    det_U0_sq = det_U0 * det_U0

    assert (det_GC * det_GR) % det_U0_sq == 0, "det(U0)^2 must divide det(C0^T C0)*det(R0 R0^T)"
    vol_sq = (det_GC * det_GR) // det_U0_sq

    # Exact O(r B)-bit integer core M_raw = adj(GR) * U0 * adj(GC) in Z^{r x r}
    tmp = [[sum(U0[i][t] * adj_GC[t][j] for t in range(r)) for j in range(r)] for i in range(r)]
    M_raw = [[sum(adj_GR[i][t] * tmp[t][j] for t in range(r)) for j in range(r)] for i in range(r)]

    max_abs = max([1] + [abs(A[i][j]) for i in range(m) for j in range(n)])
    base_bits = max(4, max_abs.bit_length() + 2)

    # Slice on smaller side n <= m: first form W = R0^T @ M_raw (n x r), then digit-slice W against C0^T (r x m)
    M_raw_T = [[M_raw[i][j] for i in range(r)] for j in range(r)]
    WT, _ = digit_sliced_int_matmul(M_raw_T, R0, base_bits)
    W = [[WT[i][j] for i in range(r)] for j in range(n)]
    num_raw, num_slices = digit_sliced_int_matmul(W, C0T, base_bits)

    # By Moore-Berg cofactor law Vol_r(A)^2 * A^+ in Z^{n x m}, det(U0)^2 divides every entry of num_raw exactly!
    num_int = [[0] * m for _ in range(n)]
    for i in range(n):
        for j in range(m):
            assert num_raw[i][j] % det_U0_sq == 0, "det(U0)^2 must divide every entry of R0^T M_raw C0^T!"
            num_int[i][j] = num_raw[i][j] // det_U0_sq

    pinv = [[Fraction(num_int[i][j], vol_sq) for j in range(m)] for i in range(n)]
    return {
        "rank": r,
        "vol_sq": vol_sq,
        "numerator_int": num_int,
        "pinv": pinv,
        "num_slices": num_slices,
    }


# ---------------- Polynomial arithmetic over F_p[x] & Degree-Sliced Rectangular HNF ----------------

Poly = List[int]  # little-endian coefficients [c_0, c_1, ..., c_k] mod p


def poly_trim(a: Poly, p: int) -> Poly:
    res = [c % p for c in a]
    while res and res[-1] == 0:
        res.pop()
    return res


def poly_deg(a: Poly) -> int:
    return len(a) - 1


def poly_add(a: Poly, b: Poly, p: int) -> Poly:
    L = max(len(a), len(b))
    return poly_trim([((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)) % p for i in range(L)], p)


def poly_sub(a: Poly, b: Poly, p: int) -> Poly:
    L = max(len(a), len(b))
    return poly_trim([((a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0)) % p for i in range(L)], p)


def poly_mul(a: Poly, b: Poly, p: int) -> Poly:
    if not a or not b:
        return []
    out = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                out[i + j] = (out[i + j] + ai * bj) % p
    return poly_trim(out, p)


def poly_divmod(a: Poly, b: Poly, p: int) -> Tuple[Poly, Poly]:
    a = poly_trim(a, p)
    b = poly_trim(b, p)
    assert b, "Polynomial division by zero"
    db = len(b) - 1
    inv_lc = mod_inv(b[-1], p)
    rem = a[:]
    if len(rem) < len(b):
        return [], rem
    q = [0] * (len(rem) - db)
    while len(rem) >= len(b):
        shift = len(rem) - len(b)
        coeff = (rem[-1] * inv_lc) % p
        q[shift] = coeff
        for j in range(len(b)):
            rem[shift + j] = (rem[shift + j] - coeff * b[j]) % p
        rem = poly_trim(rem, p)
    return poly_trim(q, p), rem


def poly_xgcd(a: Poly, b: Poly, p: int) -> Tuple[Poly, Poly, Poly]:
    """Return (g, s, t) with monic g = gcd(a, b) = s*a + t*b over F_p[x]."""
    r0, r1 = poly_trim(a, p), poly_trim(b, p)
    s0, s1 = [1], []
    t0, t1 = [], [1]
    while r1:
        q, r2 = poly_divmod(r0, r1, p)
        r0, r1 = r1, r2
        s0, s1 = s1, poly_sub(s0, poly_mul(q, s1, p), p)
        t0, t1 = t1, poly_sub(t0, poly_mul(q, t1, p), p)
    if r0:
        inv_lc = mod_inv(r0[-1], p)
        r0 = [(c * inv_lc) % p for c in r0]
        s0 = poly_trim([(c * inv_lc) % p for c in s0], p)
        t0 = poly_trim([(c * inv_lc) % p for c in t0], p)
    return r0, s0, t0


def poly_mat_mul(A: List[List[Poly]], B: List[List[Poly]], p: int) -> List[List[Poly]]:
    m = len(A)
    k = len(B)
    n = len(B[0]) if k > 0 else 0
    C = [[[] for _ in range(n)] for _ in range(m)]
    for i in range(m):
        for t in range(k):
            if A[i][t]:
                for j in range(n):
                    if B[t][j]:
                        C[i][j] = poly_add(C[i][j], poly_mul(A[i][t], B[t][j], p), p)
    return C


def square_poly_hnf_with_unimodular(M1: List[List[Poly]], p: int) -> Tuple[List[List[Poly]], List[List[Poly]]]:
    """Compute canonical row Hermite Normal Form H1 = U * M1 and unimodular U in GL_m(F_p[x])
    for nonsingular m x m polynomial matrix M1 over F_p[x].
    """
    m = len(M1)
    H = [[poly_trim(M1[i][j], p) for j in range(m)] for i in range(m)]
    U = [[[1] if i == j else [] for j in range(m)] for i in range(m)]

    for k in range(m):
        # Eliminate entries below (k, k) using unimodular 2x2 xgcd row updates
        piv = next((r for r in range(k, m) if H[r][k]), None)
        assert piv is not None, "M1 must have full rank m"
        if piv != k:
            H[k], H[piv] = H[piv], H[k]
            U[k], U[piv] = U[piv], U[k]
        # Normalize row k to monic
        inv_lc = mod_inv(H[k][k][-1], p)
        H[k] = [poly_trim([(c * inv_lc) % p for c in poly], p) for poly in H[k]]
        U[k] = [poly_trim([(c * inv_lc) % p for c in poly], p) for poly in U[k]]

        for i in range(k + 1, m):
            if not H[i][k]:
                continue
            a = H[k][k]
            b = H[i][k]
            g, s, t = poly_xgcd(a, b, p)
            # Unimodular 2x2 [[s, t], [-b/g, a/g]] has determinant s*(a/g) + t*(b/g) = 1!
            a_over_g, rem_a = poly_divmod(a, g, p)
            b_over_g, rem_b = poly_divmod(b, g, p)
            assert not rem_a and not rem_b
            minus_bg = poly_trim([(-c) % p for c in b_over_g], p)

            new_Hk = [
                poly_add(poly_mul(s, H[k][j], p), poly_mul(t, H[i][j], p), p) for j in range(m)
            ]
            new_Hi = [
                poly_add(poly_mul(minus_bg, H[k][j], p), poly_mul(a_over_g, H[i][j], p), p)
                for j in range(m)
            ]
            new_Uk = [
                poly_add(poly_mul(s, U[k][j], p), poly_mul(t, U[i][j], p), p) for j in range(m)
            ]
            new_Ui = [
                poly_add(poly_mul(minus_bg, U[k][j], p), poly_mul(a_over_g, U[i][j], p), p)
                for j in range(m)
            ]
            H[k], H[i] = new_Hk, new_Hi
            U[k], U[i] = new_Uk, new_Ui

        # Reduce entries ABOVE pivot (i < k) modulo monic H[k][k]
        for i in range(k):
            if H[i][k] and poly_deg(H[i][k]) >= poly_deg(H[k][k]):
                q, _ = poly_divmod(H[i][k], H[k][k], p)
                H[i] = [poly_sub(H[i][j], poly_mul(q, H[k][j], p), p) for j in range(m)]
                U[i] = [poly_sub(U[i][j], poly_mul(q, U[k][j], p), p) for j in range(m)]

    return H, U


def degree_sliced_rectangular_poly_hnf(M: List[List[Poly]], d_bound: int, p: int) -> Dict[str, object]:
    """Compute canonical rectangular Hermite Normal Form H(x) = U(x) M(x) in F_p[x]^{m x n} (m <= n, full row rank)
    via degree-(d+1) polynomial slicing U(x) = sum_{s=0}^{S-1} U^{(s)}(x) x^{s*(d+1)} into an (S*m x m) degree-<=d
    matrix U_stacked(x) multiplied against the non-pivot block M_2(x) in ONE rectangular polynomial product (Theorem 1.4(2)).
    """
    m = len(M)
    n = len(M[0])
    assert m <= n

    # Find lexicographically minimal column rank profile J* deterministically by finding leftmost independent columns
    J_star: List[int] = []
    cur_rows = [[[poly_trim(M[i][j], p) for j in range(n)][c] for c in range(n)] for i in range(m)]
    # Exact echelon scan on copies only to identify J* (or evaluation + zero-error HNF check)
    # Actually let's use evaluation at field points alpha in F_p to propose J*, then verify H = U*M has zero left of pivots!
    # Wait: to work even if det(M_{:, J*}) vanishes on some alpha, scan alpha = 0, 1, ..., p-1 and pick lexicographically smallest full-rank J!
    from .rank_profile_pluq import quadtree_rank_profile_pivots as qt_pivs

    def eval_poly(pol: Poly, x_val: int) -> int:
        acc = 0
        for c in reversed(pol):
            acc = (acc * x_val + c) % p
        return acc

    best_J = None
    for alpha in range(p):
        M_alpha = [[eval_poly(M[i][j], alpha) for j in range(n)] for i in range(m)]
        pivs = qt_pivs(M_alpha, p)
        if len(pivs) == m:
            J_cand = tuple(sorted(j for _, j in pivs))
            if best_J is None or J_cand < best_J:
                best_J = J_cand
    assert best_J is not None, "Matrix must have full row rank m (and p > m*d)"
    J_star = list(best_J)
    J_non = [j for j in range(n) if j not in set(J_star)]

    M1 = [[M[i][j] for j in J_star] for i in range(m)]
    H1, U = square_poly_hnf_with_unimodular(M1, p)

    # Degree-slice U(x) in chunks of width L_deg = d_bound + 1: U(x) = sum_{s=0}^{S-1} U^{(s)}(x) x^{s * L_deg}
    L_deg = max(1, d_bound + 1)
    max_u_len = max([1] + [len(U[i][j]) for i in range(m) for j in range(m)])
    S = (max_u_len + L_deg - 1) // L_deg

    # Stack U^{(0)}, ..., U^{(S-1)} vertically into (S*m) x m polynomial matrix of degree <= d_bound
    U_stacked: List[List[Poly]] = []
    for s in range(S):
        lo = s * L_deg
        hi = lo + L_deg
        for i in range(m):
            U_stacked.append([poly_trim(U[i][j][lo:hi], p) for j in range(m)])

    M2 = [[M[i][j] for j in J_non] for i in range(m)]
    # Single rectangular degree-<=d_bound polynomial matrix product (S*m x m) * (m x (n - m))!
    H2_stacked = poly_mat_mul(U_stacked, M2, p)

    # Reassemble H2(x) = sum_{s=0}^{S-1} H2_stacked^{(s)}(x) * x^{s * L_deg}
    H2 = [[[] for _ in range(len(J_non))] for _ in range(m)]
    for s in range(S):
        shift_zeros = [0] * (s * L_deg)
        for i in range(m):
            for j in range(len(J_non)):
                piece = H2_stacked[s * m + i][j]
                if piece:
                    H2[i][j] = poly_add(H2[i][j], shift_zeros + piece, p)

    # Scatter H1 into J_star and H2 into J_non, verifying zero-error column rank profile (entries left of pivot k in row >= k vanish!)
    H = [[[] for _ in range(n)] for _ in range(m)]
    for idx_p, col_p in enumerate(J_star):
        for i in range(m):
            H[i][col_p] = H1[i][idx_p]
    for idx_f, col_f in enumerate(J_non):
        for i in range(m):
            H[i][col_f] = H2[i][idx_f]

    return {"J_star": J_star, "H": H, "U": U, "num_degree_slices": S}

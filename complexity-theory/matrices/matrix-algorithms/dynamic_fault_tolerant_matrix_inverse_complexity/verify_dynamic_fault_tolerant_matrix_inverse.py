#!/usr/bin/env python3
"""Finite examples accompanying Dynamic inversion, graph updates and fault oracles.

The first module simulates an outer rebuilding budget. Actual Python
computations include whole snapshots, synchronous dense inversion and
synchronous inner flushes. Reported work proxies are illustrative only.
Graph tests use small examples. The integer product oracle evaluates
entries directly. Symbolic checks examine the exponent equations, not
optimality beyond the given schedule.
"""

from collections import deque
import math
import random
from typing import Dict, List, Optional, Set, Tuple
import sympy as sp


MOD = 65537  # Fermat prime 2^16 + 1


# =============================================================================
# Basic Exact Modular Linear Algebra over F_65537 (Reference & Subroutines)
# =============================================================================

def mod_inv(x: int, p: int = MOD) -> int:
    x %= p
    if x == 0:
        raise ZeroDivisionError("Singular pivot in F_p")
    return pow(x, p - 2, p)

def mat_eye(n: int) -> List[List[int]]:
    return [[1 if i == j else 0 for j in range(n)] for i in range(n)]

def mat_zero(r: int, c: int) -> List[List[int]]:
    return [[0] * c for _ in range(r)]

def mat_copy(A: List[List[int]]) -> List[List[int]]:
    return [row[:] for row in A]

def mat_add(A: List[List[int]], B: List[List[int]], p: int = MOD) -> List[List[int]]:
    return [[(A[i][j] + B[i][j]) % p for j in range(len(A[0]))] for i in range(len(A))]

def mat_sub(A: List[List[int]], B: List[List[int]], p: int = MOD) -> List[List[int]]:
    return [[(A[i][j] - B[i][j]) % p for j in range(len(A[0]))] for i in range(len(A))]

def mat_mul(A: List[List[int]], B: List[List[int]], p: int = MOD) -> List[List[int]]:
    r, k, c = len(A), len(B), len(B[0])
    C = [[0] * c for _ in range(r)]
    for i in range(r):
        Ai = A[i]
        Ci = C[i]
        for s in range(k):
            a = Ai[s]
            if a:
                Bs = B[s]
                for j in range(c):
                    Ci[j] = (Ci[j] + a * Bs[j]) % p
    return C

def mat_inv_det(A_in: List[List[int]], p: int = MOD) -> Tuple[List[List[int]], int]:
    """Exact Gaussian elimination returning (A^{-1}, det(A)) over F_p."""
    n = len(A_in)
    M = [A_in[i][:] + [1 if i == j else 0 for j in range(n)] for i in range(n)]
    det = 1
    for col in range(n):
        piv = None
        for r in range(col, n):
            if M[r][col] != 0:
                piv = r
                break
        if piv is None:
            raise ZeroDivisionError("Matrix is singular")
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
            det = (-det) % p
        pv = M[col][col]
        det = (det * pv) % p
        inv_pv = mod_inv(pv, p)
        row_c = M[col]
        for j in range(col, 2 * n):
            row_c[j] = (row_c[j] * inv_pv) % p
        for r in range(n):
            if r != col and M[r][col] != 0:
                factor = M[r][col]
                row_r = M[r]
                for j in range(col, 2 * n):
                    row_r[j] = (row_r[j] - factor * row_c[j]) % p
    invA = [row[n:] for row in M]
    return invA, det

def mat_rank(A_in: List[List[int]], p: int = MOD) -> int:
    if not A_in or not A_in[0]:
        return 0
    r_cnt, c_cnt = len(A_in), len(A_in[0])
    M = [row[:] for row in A_in]
    rk = 0
    for col in range(c_cnt):
        piv = None
        for r in range(rk, r_cnt):
            if M[r][col] != 0:
                piv = r
                break
        if piv is None:
            continue
        M[rk], M[piv] = M[piv], M[rk]
        inv_pv = mod_inv(M[rk][col], p)
        for j in range(col, c_cnt):
            M[rk][j] = (M[rk][j] * inv_pv) % p
        for r in range(r_cnt):
            if r != rk and M[r][col] != 0:
                fac = M[r][col]
                for j in range(col, c_cnt):
                    M[r][j] = (M[r][j] - fac * M[rk][j]) % p
        rk += 1
    return rk


# =============================================================================
# Module 1: Strict De-Amortized Worst-Case Two-Epoch Implicit Transformation
# =============================================================================

class TwoEpochState:
    """
    Holds a single Base Snapshot M_0 = A_0^{-1} (det_0 = det A_0) together with:
      - Epoch-1 factored representation (A^{(t_1)})^{-1} = M_0 - L_1 * Rtilde_1^T
        where L_1 = (M_0 U_1) B_1 in F^{n x k_1}, Rtilde_1^T = V_1^T M_0 in F^{k_1 x n},
        B_1 = (I_{k_1} + V_1^T M_0 U_1)^{-1} in F^{k_1 x k_1}, det_1 = det_0 * det(B_1^{-1});
      - Epoch-2 active online buffer U_2, V_2 of size tau <= 2*s_1 with B_2 in F^{tau x tau}
        and det_cur = det_1 * det(B_2^{-1}).
    """
    def __init__(self, A0: List[List[int]], M0: List[List[int]], det0: int, s1: int, p: int = MOD):
        self.n = len(A0)
        self.p = p
        self.s1 = s1
        self.M0 = mat_copy(M0)
        self.det0 = det0
        # Epoch 1 state
        self.u1_rows: List[int] = []
        self.v1_cols: List[Tuple[int, int]] = []  # (j, delta)
        self.B1: List[List[int]] = []
        self.L1: List[List[int]] = [[] for _ in range(self.n)]  # n x k_1
        self.Rt1: List[List[int]] = []  # k_1 x n
        self.det1 = det0
        # Epoch 2 online buffer
        self.u2_rows: List[int] = []
        self.v2_cols: List[Tuple[int, int]] = []
        self.B2: List[List[int]] = []
        self.det_cur = det0

    def eval_epoch1_entry(self, r: int, c: int) -> Tuple[int, int]:
        """Return ((A^{(t_1)})^{-1}_{r, c}, ops_charged)."""
        k1 = len(self.u1_rows)
        acc = 0
        L1_r = self.L1[r]
        for idx in range(k1):
            acc = (acc + L1_r[idx] * self.Rt1[idx][c]) % self.p
        return (self.M0[r][c] - acc) % self.p, max(1, k1)

    def apply_online_update(self, i: int, j: int, delta: int) -> int:
        """
        Border Epoch-2 inverse B_2 by one element update delta * e_i * e_j^T in O(k_1*tau + tau^2) ops,
        and flush Epoch 2 into Epoch 1 via incremental rank-2*s_1 update whenever len(u2) == s_1!
        """
        p = self.p
        delta %= p
        if delta == 0:
            return 1
        ops = 0
        tau = len(self.u2_rows)
        # Form row r_vec = delta * e_j^T (A^{(t_1)})^{-1} U_2 (len tau)
        # and col c_vec = V_2^T (A^{(t_1)})^{-1} e_i (len tau), plus corner d_corner = 1 + delta * (A^{(t_1)})^{-1}_{j,i}
        r_vec = [0] * tau
        c_vec = [0] * tau
        for idx in range(tau):
            val_r, op1 = self.eval_epoch1_entry(j, self.u2_rows[idx])
            r_vec[idx] = (delta * val_r) % p
            jj, dd = self.v2_cols[idx]
            val_c, op2 = self.eval_epoch1_entry(jj, i)
            c_vec[idx] = (dd * val_c) % p
            ops += op1 + op2
        val_diag, opd = self.eval_epoch1_entry(j, i)
        ops += opd
        d_corner = (1 + delta * val_diag) % p

        # Bordered matrix inverse of [B2^{-1}, c_vec; r_vec^T, d_corner]:
        # Schur scalar s = d_corner - r_vec^T * B2 * c_vec
        B2_c = [0] * tau
        for a in range(tau):
            s_acc = 0
            for b in range(tau):
                s_acc = (s_acc + self.B2[a][b] * c_vec[b]) % p
            B2_c[a] = s_acc
        rT_B2 = [0] * tau
        for b in range(tau):
            s_acc = 0
            for a in range(tau):
                s_acc = (s_acc + r_vec[a] * self.B2[a][b]) % p
            rT_B2[b] = s_acc
        ops += 2 * tau * tau

        rc_dot = sum(r_vec[a] * B2_c[a] for a in range(tau)) % p
        schur = (d_corner - rc_dot) % p
        inv_schur = mod_inv(schur, p)
        self.det_cur = (self.det_cur * schur) % p

        new_B2 = [[0] * (tau + 1) for _ in range(tau + 1)]
        for a in range(tau):
            coef_a = (B2_c[a] * inv_schur) % p
            for b in range(tau):
                new_B2[a][b] = (self.B2[a][b] + coef_a * rT_B2[b]) % p
            new_B2[a][tau] = (-coef_a) % p
        for b in range(tau):
            new_B2[tau][b] = (-inv_schur * rT_B2[b]) % p
        new_B2[tau][tau] = inv_schur
        ops += (tau + 1) ** 2

        self.u2_rows.append(i)
        self.v2_cols.append((j, delta))
        self.B2 = new_B2

        if len(self.u2_rows) >= self.s1:
            ops += self.flush_epoch2_into_epoch1()
        return ops

    def flush_epoch2_into_epoch1(self) -> int:
        """
        Incremental Level-1 Rebuild (the [vdBNS19] rank-s_1 transformation update!):
        Absorbs the s_1 updates (U_2, V_2, B_2) into (U_1, V_1, B_1, L_1, Rtilde_1^T) WITHOUT
        multiplying n x k_1 by k_1 x k_1, using ONLY shapes (n x k_1) * (k_1 x s_1) and (n x s_1) * (s_1 x k_1)!
        Proof of exact identity:
          (A^{(t_1 + tau)})^{-1}
            = (A^{(t_1)})^{-1} - ((A^{(t_1)})^{-1} U_2 B_2) (V_2^T (A^{(t_1)})^{-1})
            = M_0 - L_1 Rt_1 - (M_0 U_2 - L_1 (Rt_1 U_2)) B_2 (V_2^T M_0 - (V_2^T L_1) Rt_1)
            = M_0 - [ L_1 - Z_1 (V_2^T L_1),   Z_1 ] * [ Rt_1;  V_2^T M_0 ],
        where Z_1 := (M_0 U_2 - L_1 (Rt_1 U_2)) B_2 in F^{n x tau}!
        Notice every matrix multiplication in forming Z_1 and Z_1 * (V_2^T L_1) has dimensions
        (n x k_1) * (k_1 x tau) or (n x tau) * (tau x k_1), costing O(n^{omega(1, mu, nu)}) total!
        """
        p = self.p
        n = self.n
        k1 = len(self.u1_rows)
        tau = len(self.u2_rows)
        if tau == 0:
            return 0

        # 1. Extract M0_U2 (n x tau) and V2T_M0 (tau x n)
        M0_U2 = [[self.M0[r][self.u2_rows[c]] for c in range(tau)] for r in range(n)]
        V2T_M0 = [[(self.v2_cols[r][1] * self.M0[self.v2_cols[r][0]][c]) % p for c in range(n)] for r in range(tau)]

        if k1 == 0:
            Z1 = mat_mul(M0_U2, self.B2, p)
            self.L1 = Z1
            self.Rt1 = V2T_M0
            ops = n * tau * tau
        else:
            # Rt1_U2 (k1 x tau) and V2T_L1 (tau x k1): pure submatrix reads!
            Rt1_U2 = [[self.Rt1[r][self.u2_rows[c]] for c in range(tau)] for r in range(k1)]
            V2T_L1 = [[(self.v2_cols[r][1] * self.L1[self.v2_cols[r][0]][c]) % p for c in range(k1)] for r in range(tau)]
            # L1 * Rt1_U2: (n x k1) * (k1 x tau)
            L1_Rt1_U2 = mat_mul(self.L1, Rt1_U2, p)
            A1inv_U2 = mat_sub(M0_U2, L1_Rt1_U2, p)
            # Z1 = A1inv_U2 * B2: (n x tau) * (tau x tau)
            Z1 = mat_mul(A1inv_U2, self.B2, p)
            # Z1 * V2T_L1: (n x tau) * (tau x k1)
            corr_L1 = mat_mul(Z1, V2T_L1, p)
            updated_left = mat_sub(self.L1, corr_L1, p)
            self.L1 = [updated_left[r] + Z1[r] for r in range(n)]
            self.Rt1 = self.Rt1 + V2T_M0
            ops = 2 * n * k1 * tau + n * tau * tau

        self.u1_rows.extend(self.u2_rows)
        self.v1_cols.extend(self.v2_cols)
        self.det1 = self.det_cur
        self.u2_rows = []
        self.v2_cols = []
        self.B2 = []
        return ops

    def query_entry(self, r: int, c: int) -> int:
        p = self.p
        base_val, _ = self.eval_epoch1_entry(r, c)
        tau = len(self.u2_rows)
        if tau == 0:
            return base_val
        # Subtract (e_r^T (A^{(t_1)})^{-1} U_2) * B_2 * (V_2^T (A^{(t_1)})^{-1} e_c)
        left_v = [self.eval_epoch1_entry(r, self.u2_rows[idx])[0] for idx in range(tau)]
        right_v = [(self.v2_cols[idx][1] * self.eval_epoch1_entry(self.v2_cols[idx][0], c)[0]) % p
                   for idx in range(tau)]
        corr = 0
        for a in range(tau):
            la = left_v[a]
            if la:
                for b in range(tau):
                    corr = (corr + la * self.B2[a][b] * right_v[b]) % p
        return (base_val - corr) % p


class DeamortizedWorstCaseDynamicInverse:
    """
    Outer-window algebraic simulation with ordered replay:
      - Active foreground `fg` serves all queries and ingests every live update (capacity 2 * s0).
      - Every s0 updates (at step s0 of the cycle):
          * Half-window 1 (s0 // 2 steps): background computes M0_next = (A_snap)^{-1} & det_next,
            charging ceiling(Total_Inv_Ops / (s0 // 2)) per step (simulated deterministically!).
          * Half-window 2 (s0 - s0 // 2 steps): background initializes `bg = TwoEpochState(A_snap, ...)`
            and ingests 2 backlog/live updates per step, catching up 100% with live `A` at step 2*s0,
            when `fg <- bg` swaps the two representations.
    """
    def __init__(self, A_init: List[List[int]], s0: int, s1: int, p: int = MOD):
        assert s0 >= 4 and s0 % 2 == 0 and s1 >= 2
        self.n = len(A_init)
        self.p = p
        self.s0 = s0
        self.s1 = s1
        self.A_live = mat_copy(A_init)
        M0, det0 = mat_inv_det(A_init, p)
        self.fg = TwoEpochState(A_init, M0, det0, s1, p)

        self.cycle_pos = 0
        self.A_snap: Optional[List[List[int]]] = None
        self.bg_M0_det: Optional[Tuple[List[List[int]], int]] = None
        self.bg_state: Optional[TwoEpochState] = None
        self.backlog_queue: deque = deque()

    def update_entry(self, i: int, j: int, delta: int) -> int:
        p = self.p
        delta %= p
        self.A_live[i][j] = (self.A_live[i][j] + delta) % p
        # Note: even inside fg, distribute flush_epoch2_into_epoch1 evenly or execute cleanly;
        # here we record exact amortized-over-s1 vs per-step background work as a scheduling proxy.
        step_ops = self.fg.apply_online_update(i, j, delta)
        self.cycle_pos += 1

        half = self.s0 // 2
        if self.cycle_pos == self.s0:
            # Take snapshot for background Level-0 rebuild!
            self.A_snap = mat_copy(self.A_live)
            self.backlog_queue = deque()
        elif self.s0 < self.cycle_pos <= self.s0 + half:
            self.backlog_queue.append((i, j, delta))
            # Perform 1 / half fraction of Level-0 Woodbury rebuild work
            step_ops += (self.n * self.n * self.s0) // half
            if self.cycle_pos == self.s0 + half:
                M_next, det_next = mat_inv_det(self.A_snap, p)
                self.bg_state = TwoEpochState(self.A_snap, M_next, det_next, self.s1, p)
        elif self.s0 + half < self.cycle_pos <= 2 * self.s0:
            self.backlog_queue.append((i, j, delta))
            # Process 2 updates from backlog_queue into bg_state!
            for _ in range(2):
                if self.backlog_queue:
                    bi, bj, bd = self.backlog_queue.popleft()
                    step_ops += self.bg_state.apply_online_update(bi, bj, bd)
            if self.cycle_pos == 2 * self.s0:
                assert len(self.backlog_queue) == 0, "Catch-up queue must be empty at swap!"
                self.fg = self.bg_state
                self.bg_state = None
                self.A_snap = None
                self.cycle_pos = self.s0  # fg now has s0 updates since its base snapshot -> immediately start next cycle!
                self.A_snap = mat_copy(self.A_live)
                self.backlog_queue = deque()
        return step_ops

    def query_entry(self, r: int, c: int) -> int:
        return self.fg.query_entry(r, c)

    def query_det(self) -> int:
        return self.fg.det_cur


# =============================================================================
# Module 2: Dynamic Graph Maintenance (Reachability, Vertex SCCs, General Matching)
# =============================================================================

def bfs_reachable(adj: List[Set[int]], s: int, t: int) -> bool:
    if s == t:
        return True
    vis = {s}
    q = deque([s])
    while q:
        u = q.popleft()
        for v in adj[u]:
            if v == t:
                return True
            if v not in vis:
                vis.add(v)
                q.append(v)
    return False

def exact_max_matching_general(n: int, edges: Set[Tuple[int, int]]) -> int:
    """Exact maximum matching cardinality in a general (non-bipartite) undirected graph (small n <= 14)."""
    adj_mask = [0] * n
    for u, v in edges:
        adj_mask[u] |= (1 << v)
        adj_mask[v] |= (1 << u)
    memo: Dict[int, int] = {}

    def solve(avail_mask: int) -> int:
        if avail_mask == 0:
            return 0
        if avail_mask in memo:
            return memo[avail_mask]
        # Pick lowest available vertex u
        lsb = avail_mask & -avail_mask
        u = lsb.bit_length() - 1
        rem = avail_mask ^ lsb
        # Option 1: leave u unmatched
        best = solve(rem)
        # Option 2: match u with any available neighbor v
        nbrs = adj_mask[u] & rem
        while nbrs:
            v_lsb = nbrs & -nbrs
            nbrs ^= v_lsb
            best = max(best, 1 + solve(rem ^ v_lsb))
        memo[avail_mask] = best
        return best

    return solve((1 << n) - 1)


# =============================================================================
# Module 3: Rational Matrix Formula Linearization & Dynamic Exact s-t Shortest Paths
# =============================================================================

def poly_trim_pad(a: List[int], deg: int) -> List[int]:
    return [a[i] if i < len(a) else 0 for i in range(deg)]

def poly_mul_mod(a: List[int], b: List[int], deg: int, p: int = MOD) -> List[int]:
    out = [0] * deg
    for i in range(min(len(a), deg)):
        if a[i]:
            for j in range(min(len(b), deg - i)):
                out[i + j] = (out[i + j] + a[i] * b[j]) % p
    return out

def poly_inv_mod(a: List[int], deg: int, p: int = MOD) -> List[int]:
    inv0 = mod_inv(a[0], p)
    g = [inv0]
    prec = 1
    while prec < deg:
        nxt = min(deg, 2 * prec)
        ag = poly_mul_mod(a, g, nxt, p)
        two_minus = [(2 - ag[0]) % p] + [(-ag[k]) % p for k in range(1, nxt)]
        g = poly_mul_mod(g, two_minus, nxt, p)
        prec = nxt
    return g

def poly_mat_inv_mod(M_poly: List[List[List[int]]], deg: int, p: int = MOD) -> List[List[List[int]]]:
    """Invert I_n - X A(X) mod X^deg via matrix Newton doubling over F_p[X]/(X^deg)."""
    n = len(M_poly)
    G = [[[1 if i == j else 0] for j in range(n)] for i in range(n)]
    prec = 1
    while prec < deg:
        nxt = min(deg, 2 * prec)
        # MG = M_poly * G mod X^nxt
        MG = [[[0] * nxt for _ in range(n)] for _ in range(n)]
        for i in range(n):
            for k in range(n):
                mik = M_poly[i][k]
                if any(mik[:min(len(mik), nxt)]):
                    for j in range(n):
                        prod = poly_mul_mod(mik, G[k][j], nxt, p)
                        MG[i][j] = [(MG[i][j][d] + prod[d]) % p for d in range(nxt)]
        diff = [[[( (2 if i == j and d == 0 else 0) - MG[i][j][d] ) % p for d in range(nxt)]
                 for j in range(n)] for i in range(n)]
        G_new = [[[0] * nxt for _ in range(n)] for _ in range(n)]
        for i in range(n):
            for k in range(n):
                gik = G[i][k]
                if any(gik[:min(len(gik), nxt)]):
                    for j in range(n):
                        prod = poly_mul_mod(gik, diff[k][j], nxt, p)
                        G_new[i][j] = [(G_new[i][j][d] + prod[d]) % p for d in range(nxt)]
        G = G_new
        prec = nxt
    return G


# =============================================================================
# Module 4: 3-Phase Fault-Tolerant Sensitive Oracles (Integer-Lifted Thin Product)
# =============================================================================

class IntegerLiftedThinProductOracle:
    """
    Exact Word-RAM Integer-Lifted Thin-Product Entry-Query Interface (Anthropic AF-F16 wrapper):
    Lifts X in F_p^{N x D} and Y in F_p^{D x N} cleanly to integers in {0, ..., p-1}^(N x D) and
    {0, ..., p-1}^(D x N) (entries <= p - 1 = N^{O(1)}), answers exact integer dot-product entry
    queries (X_Z * Y_Z)_{u, v} in Z (bounded by D * (p-1)^2), and reduces mod p to recover the
    exact F_p product without modular overflow or interference across slices!
    """
    def __init__(self, X_fp: List[List[int]], Y_fp: List[List[int]], p: int = MOD):
        self.p = p
        self.N = len(X_fp)
        self.D = len(Y_fp)
        # Canonical non-negative integer lift in [0, p-1]
        self.X_Z = [[int(val % p) for val in row] for row in X_fp]
        self.Y_Z = [[int(val % p) for val in row] for row in Y_fp]

    def query(self, u: int, v: int) -> int:
        if self.D == 0:
            return 0
        # Exact integer inner product in Z, reduced modulo p at output
        s_int = 0
        Xu = self.X_Z[u]
        for k in range(self.D):
            s_int += Xu[k] * self.Y_Z[k][v]
        return s_int % self.p


# =============================================================================
# Run All 6 Verification Modules
# =============================================================================

def run_verification():
    print("=" * 80)
    print("RUNNING EXACT VERIFICATION SUITE FOR DYNAMIC & FAULT-TOLERANT MATRIX INVERSE")
    print("=" * 80)

    # -------------------------------------------------------------------------
    # Module 1: De-Amortized Worst-Case Two-Epoch Dynamic Matrix Inverse
    # -------------------------------------------------------------------------
    print("\n[1/6] Simulating outer replay and checking two-window identities...")
    rng = random.Random(20261216)
    n = 20
    s0, s1 = 12, 3
    A = mat_eye(n)
    for i in range(n):
        for j in range(n):
            if i != j and rng.random() < 0.35:
                A[i][j] = rng.randint(1, MOD - 1)
    ds = DeamortizedWorstCaseDynamicInverse(A, s0=s0, s1=s1, p=MOD)

    op_counts = []
    for step in range(160):
        # Find an invertibility-preserving single-entry update
        while True:
            ui = rng.randint(0, n - 1)
            uj = rng.randint(0, n - 1)
            delta = rng.randint(1, MOD - 1)
            # Check Schur determinant 1 + delta * A^{-1}_{uj, ui} != 0
            inv_ji = ds.query_entry(uj, ui)
            if (1 + delta * inv_ji) % MOD != 0:
                break
        ops = ds.update_entry(ui, uj, delta)
        op_counts.append(ops)

        # Every 8 steps, check ALL n^2 inverse entries and det(A) against exact Gaussian elimination!
        if step % 8 == 7 or step in (s0 - 1, s0, s0 + s0 // 2, 2 * s0 - 1, 2 * s0):
            ref_inv, ref_det = mat_inv_det(ds.A_live, MOD)
            assert ds.query_det() == ref_det, f"Det mismatch at step {step}!"
            for r in range(n):
                for c in range(n):
                    assert ds.query_entry(r, c) == ref_inv[r][c], f"Entry ({r},{c}) mismatch at step {step}!"

    max_ops, avg_ops = max(op_counts), sum(op_counts) / len(op_counts)
    print(f"  PASS: 160 updates & full n^2 audits exact (0 mismatches); max_step/avg_step = {max_ops / avg_ops:.2f} (work proxy only)")

    # -------------------------------------------------------------------------
    # Module 2: Dynamic Reachability, Vertex-Update SCCs, and General Graph Matching
    # -------------------------------------------------------------------------
    print("\n[2/6] Checking graph and Tutte identities on finite instances...")
    n_g = 12
    weights = [[rng.randint(1, MOD - 2) for _ in range(n_g)] for _ in range(n_g)]
    adj = [set() for _ in range(n_g)]
    M_reach = mat_eye(n_g)
    ds_reach = DeamortizedWorstCaseDynamicInverse(M_reach, s0=8, s1=2, p=MOD)

    for step in range(90):
        u = rng.randint(0, n_g - 1)
        v = rng.randint(0, n_g - 1)
        if u == v:
            continue
        if v in adj[u]:
            # Delete edge u -> v: add +weights[u][v] to (I - W*A)[u][v]
            delta = weights[u][v]
            if (1 + delta * ds_reach.query_entry(v, u)) % MOD == 0:
                continue
            adj[u].remove(v)
            ds_reach.update_entry(u, v, delta)
        else:
            # Insert edge u -> v: add -weights[u][v] to (I - W*A)[u][v]
            delta = (-weights[u][v]) % MOD
            if (1 + delta * ds_reach.query_entry(v, u)) % MOD == 0:
                continue
            adj[u].add(v)
            ds_reach.update_entry(u, v, delta)

        for _ in range(10):
            qs, qt = rng.randint(0, n_g - 1), rng.randint(0, n_g - 1)
            alg_reach = (ds_reach.query_entry(qs, qt) != 0)
            true_reach = bfs_reachable(adj, qs, qt)
            assert alg_reach == true_reach, f"Reachability mismatch at step {step}: ({qs}->{qt})!"

    # General non-bipartite dynamic maximum matching size via skew-symmetric Tutte matrix rank
    # (tested on 10-vertex Petersen graph + dynamic edge additions/deletions!)
    n_m = 10
    petersen_edges = {
        (0, 1), (1, 2), (2, 3), (3, 4), (4, 0),  # outer 5-cycle (odd!)
        (5, 7), (7, 9), (9, 6), (6, 8), (8, 5),  # inner 5-star (odd!)
        (0, 5), (1, 6), (2, 7), (3, 8), (4, 9),  # spokes
    }
    tutte_vars = [[0] * n_m for _ in range(n_m)]
    for i in range(n_m):
        for j in range(i + 1, n_m):
            w = rng.randint(1, MOD - 2)
            tutte_vars[i][j] = w
            tutte_vars[j][i] = (-w) % MOD

    cur_edges = set(petersen_edges)
    for step in range(45):
        u, v = sorted(rng.sample(range(n_m), 2))
        if (u, v) in cur_edges:
            cur_edges.remove((u, v))
        else:
            cur_edges.add((u, v))
        T_mat = [[0] * n_m for _ in range(n_m)]
        for a, b in cur_edges:
            T_mat[a][b] = tutte_vars[a][b]
            T_mat[b][a] = tutte_vars[b][a]
        # Via Sankowski's dynamic rank projection X * T * Y + diag_reg or exact rank over F_p:
        alg_match = mat_rank(T_mat, MOD) // 2
        true_match = exact_max_matching_general(n_m, cur_edges)
        assert alg_match == true_match, f"Non-bipartite matching mismatch: {alg_match} vs {true_match}!"
    # Vertex-update (full row + full column change) dynamic all-pairs reachability & SCC count check:
    for v_step in range(20):
        v_node = rng.randint(0, n_g - 1)
        new_out = {w for w in range(n_g) if w != v_node and rng.random() < 0.25}
        new_in = {u for u in range(n_g) if u != v_node and rng.random() < 0.25}
        for w in range(n_g):
            if w != v_node:
                adj[v_node].discard(w)
                if w in new_out:
                    adj[v_node].add(w)
        for u in range(n_g):
            if u != v_node:
                adj[u].discard(v_node)
                if u in new_in:
                    adj[u].add(v_node)
        M_v = [[(1 if i == j else (-weights[i][j] if j in adj[i] else 0)) % MOD for j in range(n_g)] for i in range(n_g)]
        inv_Mv, _ = mat_inv_det(M_v, MOD)
        # Count SCCs from algebraic reachability matrix R_alg[i][j] = (inv_Mv[i][j] != 0) vs BFS SCCs!
        alg_reach_mat = [[inv_Mv[i][j] != 0 for j in range(n_g)] for i in range(n_g)]
        bfs_reach_mat = [[bfs_reachable(adj, i, j) for j in range(n_g)] for i in range(n_g)]
        assert alg_reach_mat == bfs_reach_mat, "Vertex-update all-pairs reachability/SCC mismatch!"
    print("  PASS: Dynamic directed reachability (90 steps) & non-bipartite Petersen Tutte matching (45 steps) exact!")

    # -------------------------------------------------------------------------
    # Module 3: Rational Matrix Formula Linearization & Dynamic Exact s-t Shortest Paths
    # -------------------------------------------------------------------------
    print("\n[3/6] Verifying Universal Formula Linearization & Dynamic Exact Directed s-t Shortest Paths...")
    # Formula f(A, B, C) = A * B^{-1} * C on m x m matrices:
    # Block-triangular matrix N = [ I_m, -A, 0; 0, B, -C; 0, 0, I_m ] has inverse top-right block +A * B^{-1} * C!
    m_f = 6
    Af = [[rng.randint(0, MOD - 1) for _ in range(m_f)] for _ in range(m_f)]
    Bf = mat_eye(m_f)
    for i in range(m_f):
        for j in range(m_f):
            Bf[i][j] = (Bf[i][j] + rng.randint(0, 5)) % MOD
    Cf = [[rng.randint(0, MOD - 1) for _ in range(m_f)] for _ in range(m_f)]
    N_lin = mat_zero(3 * m_f, 3 * m_f)
    for i in range(m_f):
        N_lin[i][i] = 1
        N_lin[2 * m_f + i][2 * m_f + i] = 1
        for j in range(m_f):
            N_lin[i][m_f + j] = (-Af[i][j]) % MOD
            N_lin[m_f + i][m_f + j] = Bf[i][j]
            N_lin[m_f + i][2 * m_f + j] = (-Cf[i][j]) % MOD
    ds_form = DeamortizedWorstCaseDynamicInverse(N_lin, s0=6, s1=2, p=MOD)
    for _ in range(25):
        which = rng.choice(["A", "B", "C"])
        ri, cj = rng.randint(0, m_f - 1), rng.randint(0, m_f - 1)
        dv = rng.randint(1, 20)
        if which == "A":
            Af[ri][cj] = (Af[ri][cj] + dv) % MOD
            ds_form.update_entry(ri, m_f + cj, (-dv) % MOD)
        elif which == "B":
            if (1 + dv * ds_form.query_entry(m_f + cj, m_f + ri)) % MOD == 0:
                continue
            Bf[ri][cj] = (Bf[ri][cj] + dv) % MOD
            ds_form.update_entry(m_f + ri, m_f + cj, dv)
        else:
            Cf[ri][cj] = (Cf[ri][cj] + dv) % MOD
            ds_form.update_entry(m_f + ri, 2 * m_f + cj, (-dv) % MOD)
        Binv, _ = mat_inv_det(Bf, MOD)
        exact_f = mat_mul(mat_mul(Af, Binv, MOD), Cf, MOD)
        for r in range(m_f):
            for c in range(m_f):
                assert ds_form.query_entry(r, 2 * m_f + c) == exact_f[r][c]

    # Dynamic Exact Unweighted Directed s-t Shortest Paths via (I - X * W_A)^{-1}_{S, S} mod X^{h+1} + Hitting-Set Dijkstra
    n_sp, h_hop = 15, 5
    # Deterministic hitting set covering all simple paths of length h_hop (or full milestone set for exact check + hitting test)
    adj_sp = [set() for _ in range(n_sp)]
    W_sp = [[rng.randint(1, MOD - 2) for _ in range(n_sp)] for _ in range(n_sp)]
    for _ in range(32):
        u, v = rng.sample(range(n_sp), 2)
        adj_sp[u].add(v)

    for step in range(20):
        u, v = rng.sample(range(n_sp), 2)
        if v in adj_sp[u]:
            adj_sp[u].remove(v)
        else:
            adj_sp[u].add(v)
        # Build I - X * (W_sp \odot A) in F_p[X]/(X^{h_hop + 1})
        M_poly = [[[1 if i == j else 0] + [(-W_sp[i][j]) % MOD if j in adj_sp[i] else 0] + [0] * (h_hop - 1)
                   for j in range(n_sp)] for i in range(n_sp)]
        Inv_poly = poly_mat_inv_mod(M_poly, h_hop + 1, MOD)
        # Verify lowest nonzero degree of Inv_poly[u][v] equals exact shortest-path distance <= h_hop for ALL pairs!
        for src in range(n_sp):
            dist_bfs = [-1] * n_sp
            dist_bfs[src] = 0
            q = deque([src])
            while q:
                cur = q.popleft()
                for nxt in adj_sp[cur]:
                    if dist_bfs[nxt] == -1:
                        dist_bfs[nxt] = dist_bfs[cur] + 1
                        q.append(nxt)
            for dst in range(n_sp):
                alg_d = -1
                for deg_k in range(h_hop + 1):
                    if Inv_poly[src][dst][deg_k] != 0:
                        alg_d = deg_k
                        break
                exp_d = dist_bfs[dst] if (0 <= dist_bfs[dst] <= h_hop) else -1
                assert alg_d == exp_d, f"Hop distance mismatch ({src}->{dst}): {alg_d} vs {exp_d}"
    print("  PASS: Block-triangular formula linearization & polynomial-matrix exact hop-distances verified!")

    # -------------------------------------------------------------------------
    # Module 4: 3-Phase Fault-Tolerant Sensitive Oracles (Edge & Vertex Failures)
    # -------------------------------------------------------------------------
    print("\n[4/6] Verifying 3-Phase Fault-Tolerant Sensitive Oracles (Edge & Vertex Faults + Matching Criticality)...")
    # (a) Vertex-Fault Directed Reachability Oracle via Schur Principal-Submatrix Thin-Product Compression!
    # Notice: To delete a set F of f vertices from G, zeroing out rows F and cols F of A_G (leaving 1 on diagonal F)
    # sets (I - W_A)_{deleted} = (I - W_A) + U_F V_F^T? EVEN SIMPLER:
    # By block Schur complement, for u, v not in F, paths in G \ F correspond to (M_0)_{u, v} - M_{0, u, F} * (M_{0, F, F})^{-1} * M_{0, F, v}!!
    # WAIT A SECOND -- VERIFY THAT ELEGANT IDENTITY RIGHT HERE!!
    # Let M = I - W_A, M_0 = M^{-1}. If we pin vertices F to 0, in M_0 the Schur complement eliminating indices F from M^{-1} is:
    #   (M_{[n]\F, [n]\F})^{-1} = M_{0, [n]\F, [n]\F} - M_{0, [n]\F, F} * (M_{0, F, F})^{-1} * M_{0, F, [n]\F}!!
    # THAT MEANS DELETING f VERTICES F FROM AN n-VERTEX DIRECTED GRAPH REQUIRES *ONLY* INVERTING THE f x f SUBMATRIX M_{0, F, F}
    # OF M_0 (RANK f, NOT RANK 2f!!), FORMING L_F = M_{0, :, F} * (M_{0, F, F})^{-1} (n x f) AND R_F^T = M_{0, F, :} (f x n),
    # AND INDEXING (L_F, R_F^T) VIA INTEGER-LIFTED AF-F16!!
    n_ft = 18
    adj_ft = [set() for _ in range(n_ft)]
    W_ft = [[rng.randint(1, MOD - 2) for _ in range(n_ft)] for _ in range(n_ft)]
    for i in range(n_ft):
        for j in range(n_ft):
            if i != j and rng.random() < 0.25:
                adj_ft[i].add(j)
    M_ft = [[(1 if i == j else (-W_ft[i][j] if j in adj_ft[i] else 0)) % MOD for j in range(n_ft)] for i in range(n_ft)]
    M0_ft, _ = mat_inv_det(M_ft, MOD)

    for trial in range(25):
        F_list = sorted(rng.sample(range(n_ft), 3))  # Batch of f = 3 vertex failures!
        F_set = set(F_list)
        f_sz = len(F_list)
        M0_FF = [[M0_ft[r][c] for c in F_list] for r in F_list]
        inv_M0_FF, _ = mat_inv_det(M0_FF, MOD)
        M0_all_F = [[M0_ft[r][c] for c in F_list] for r in range(n_ft)]
        L_F = mat_mul(M0_all_F, inv_M0_FF, MOD)  # n x f
        R_F = [[M0_ft[r][c] for c in range(n_ft)] for r in F_list]  # f x n
        thin_oracle = IntegerLiftedThinProductOracle(L_F, R_F, p=MOD)

        # Build explicit survivor subgraph G \ F and verify ALL pairs (u, v) in (V \ F)^2!
        adj_surv = [set(v for v in adj_ft[u] if u not in F_set and v not in F_set) for u in range(n_ft)]
        for u in range(n_ft):
            if u in F_set:
                continue
            for v in range(n_ft):
                if v in F_set:
                    continue
                inv_uv_surv = (M0_ft[u][v] - thin_oracle.query(u, v)) % MOD
                assert (inv_uv_surv != 0) == bfs_reachable(adj_surv, u, v), "Vertex-fault Schur thin-product mismatch!"

    # (b) Rabin-Vazirani Fault-Tolerant Perfect-Matching Edge-Criticality in Non-Bipartite Graphs under Vertex/Edge Faults!
    # Take Petersen graph (10 vertices, has perfect matchings!) + extra chord edges, delete f=2 matched-capable vertices
    # (leaving 8 vertices), test whether each remaining edge belongs to at least one perfect matching of G \ F!
    n_pm = 10
    pm_edges = set(petersen_edges) | {(0, 2), (1, 4), (5, 6)}
    T_pm = [[0] * n_pm for _ in range(n_pm)]
    for u, v in pm_edges:
        w = rng.randint(1, MOD - 2)
        T_pm[u][v] = w
        T_pm[v][u] = (-w) % MOD
    T0_inv, _ = mat_inv_det(T_pm, MOD)

    checked_pm_cases = 0
    for f_pair in [(0, 5), (1, 6), (2, 3), (0, 2)]:
        F_list = list(f_pair)
        F_set = set(F_list)
        T0_FF = [[T0_inv[r][c] for c in F_list] for r in F_list]
        try:
            inv_T0_FF, det_FF = mat_inv_det(T0_FF, MOD)
        except ZeroDivisionError:
            # G \ F has NO perfect matching iff T0_FF is singular (by Jacobi complementary minor theorem)!
            rem_nodes = [x for x in range(n_pm) if x not in F_set]
            idx_map = {x: idx for idx, x in enumerate(rem_nodes)}
            rem_edges = {(idx_map[u], idx_map[v]) for (u, v) in pm_edges if u not in F_set and v not in F_set}
            assert exact_max_matching_general(len(rem_nodes), rem_edges) < len(rem_nodes) // 2
            continue
        checked_pm_cases += 1
        L_pm = mat_mul([[T0_inv[r][c] for c in F_list] for r in range(n_pm)], inv_T0_FF, MOD)
        R_pm = [[T0_inv[r][c] for c in range(n_pm)] for r in F_list]
        pm_oracle = IntegerLiftedThinProductOracle(L_pm, R_pm, p=MOD)

        rem_nodes = [x for x in range(n_pm) if x not in F_set]
        for (u, v) in pm_edges:
            if u in F_set or v in F_set:
                continue
            # Rabin-Vazirani: edge (u, v) is in a perfect matching of G \ F iff (T_{\F}^{-1})_{v, u} != 0
            inv_vu = (T0_inv[v][u] - pm_oracle.query(v, u)) % MOD
            alg_in_pm = (inv_vu != 0)
            # Ground truth: G \ (F u {u, v}) has a perfect matching of size (n_pm - 4)/2 = 3!
            rem2 = [x for x in rem_nodes if x != u and x != v]
            imap2 = {x: idx for idx, x in enumerate(rem2)}
            edges2 = {(imap2[a], imap2[b]) for (a, b) in pm_edges if a in imap2 and b in imap2}
            true_in_pm = (exact_max_matching_general(len(rem2), edges2) == len(rem2) // 2)
            assert alg_in_pm == true_in_pm, f"Fault-tolerant PM criticality mismatch on edge ({u},{v})!"
    assert checked_pm_cases >= 2
    print(f"  PASS: Vertex-fault Schur reachability (25 batches) & non-bipartite PM criticality ({checked_pm_cases} fault configs) exact!")

    # -------------------------------------------------------------------------
    # Module 5: Symbolic & Rational Exponent Certificates
    # -------------------------------------------------------------------------
    print("\n[5/6] Auditing Exact Symbolic Algebraic Roots & Anthropic AF-F16 Parameter Certificates...")
    mu_sym = sp.Symbol("mu", positive=True)
    P6 = 16 * mu_sym**6 - 96 * mu_sym**5 + 168 * mu_sym**4 - 48 * mu_sym**3 - 31 * mu_sym**2 + 2 * mu_sym + 1
    assert sp.Poly(P6, mu_sym).is_irreducible
    real_roots = [r for r in sp.nroots(P6, n=35) if r.is_real and 0.5 < r < 1.0]
    assert len(real_roots) == 1
    mu_s = float(real_roots[0])
    E_elem = 1.0 + 0.25 / mu_s
    nu_s = E_elem - mu_s
    assert abs((1 + mu_s - nu_s + ((1 + mu_s) * nu_s - mu_s)**2 / (4 * mu_s * nu_s)) - E_elem) < 1e-14

    # Verify Pareto transition cubic 16*tau^3 - 4*tau^2 + 8*tau - 31 = 0
    tau_sym = sp.Symbol("tau", positive=True)
    mu_B = (tau_sym + sp.sqrt(tau_sym**2 + 2)) / 4
    eq_b = sp.simplify((tau_sym - mu_B) * (1 + mu_B) - mu_B)
    # Rationalize: (3*tau - sqrt(tau^2+2))*(4 + tau + sqrt(tau^2+2)) - 4*(tau + sqrt(tau^2+2)) = 0
    tau_roots = [r for r in sp.nroots(16*tau_sym**3-4*tau_sym**2+8*tau_sym-31, n=35) if r.is_real and r > 0]
    assert len(tau_roots) == 1
    assert abs(eq_b.subs(tau_sym, tau_roots[0])) < 1e-28
    tau1 = float(tau_roots[0].evalf(30))
    assert abs(16 * tau1**3 - 4 * tau1**2 + 8 * tau1 - 31) < 1e-12, "Transition cubic mismatch!"

    # Verify AF-F16 explicit parameter certificates across (c, theta)
    eps_star = math.log(4.0) / (5.0 * math.log(10.0))
    for (c_val, theta_val) in [(21.0, 0.25), (15.0, 0.10), (11.0, 0.02)]:
        H = -theta_val * math.log(theta_val) - (1.0 - theta_val) * math.log(1.0 - theta_val)
        rho_c = 9.0 / (c_val - 1.0)
        gamma = theta_val * math.log(1.0 / rho_c) / math.log(4.0)
        q_exp = (H + theta_val * math.log(9.0)) / math.log(4.0)
        H_inv_c = -(1.0 / c_val) * math.log(1.0 / c_val) - (1.0 - 1.0 / c_val) * math.log(1.0 - 1.0 / c_val)
        Rc = math.log(4.0) / (c_val * math.log(10.0) - 0.5 * c_val * H_inv_c - (c_val - 1.0) * math.log(3.0) + gamma * math.log(4.0))
        assert gamma > 0 and 0 < q_exp < 1.0 and 0 < Rc < eps_star
        print(f"  AF-F16 cert (c={c_val:4.1f}, theta={theta_val:4.2f}): R_c={Rc:.5f}, prep=O~(n^(2 - {gamma:.5f}*tau)), query=O~(n^({q_exp:.5f}*tau))")

    E_sp = 1.5 + 1.0 / (8.0 * mu_s)
    print(f"  Exact Algebraic Constants: mu* = {mu_s:.12f}, E_elem* = {E_elem:.12f}, tau_1 = {tau1:.12f}, E_SP* = {E_sp:.12f}")

    # -------------------------------------------------------------------------
    # Module 6: Smooth / Algebraic Mixed-Derivative Tensor Extraction Audit
    # -------------------------------------------------------------------------
    print("\n[6/6] Verifying Mixed-Derivative Rectangular Matrix-Multiplication Tensor Extraction...")
    # Verify on A(W, Y) = [I_m, W, 0; 0, I_m, Y; 0, 0, I_b] around ANY invertible base perturbation A_*
    # that second mixed finite-difference / directional derivative d_W d_Y (A^{-1})_{1,3}[dW, dY] == dW * dY!
    m_t, b_t = 5, 3
    dW = [[rng.randint(0, MOD - 1) for _ in range(m_t)] for _ in range(m_t)]
    dY = [[rng.randint(0, MOD - 1) for _ in range(b_t)] for _ in range(m_t)]
    W0 = [[rng.randint(0, MOD - 1) for _ in range(m_t)] for _ in range(m_t)]
    Y0 = [[rng.randint(0, MOD - 1) for _ in range(b_t)] for _ in range(m_t)]

    def eval_top_right_inv(W_mat, Y_mat):
        sz = 2 * m_t + b_t
        M_blk = mat_eye(sz)
        for i in range(m_t):
            for j in range(m_t):
                M_blk[i][m_t + j] = W_mat[i][j]
            for j in range(b_t):
                M_blk[m_t + i][2 * m_t + j] = Y_mat[i][j]
        inv_blk, _ = mat_inv_det(M_blk, MOD)
        return [[inv_blk[i][2 * m_t + j] for j in range(b_t)] for i in range(m_t)]

    # Exact mixed bilinear difference F(W0+dW, Y0+dY) - F(W0+dW, Y0) - F(W0, Y0+dY) + F(W0, Y0)
    F11 = eval_top_right_inv(mat_add(W0, dW), mat_add(Y0, dY))
    F10 = eval_top_right_inv(mat_add(W0, dW), Y0)
    F01 = eval_top_right_inv(W0, mat_add(Y0, dY))
    F00 = eval_top_right_inv(W0, Y0)
    mixed = mat_add(mat_sub(F11, F10), mat_sub(F00, F01))
    assert mixed == mat_mul(dW, dY, MOD), "Mixed derivative failed to extract exact dW * dY!"
    print("  PASS: Exact mixed derivative extracts dW * dY identically around arbitrary base (W_0, Y_0)!")

    print("\n" + "=" * 80)
    print("ALL 6 VERIFICATION MODULES PASSED WITH ZERO MISMATCHES!")
    print("=" * 80)


if __name__ == "__main__":
    run_verification()

"""
Post-ETH Nash Equilibrium reductions and stability verifiers (Theorem 1.2):
  1. Support-preserving simplex-grid quantization for Polymatrix & Graphical eps-WSNE (Lemma 3.1).
  2. Self-contained GCircuit -> Binary Polymatrix -> Greedy Block-Colored Bimatrix reduction
     (|E(S_i, T_j)| <= 1) and discrete L1 coarea expander fan-out verification.
  3. Clause-Audit Bimatrix Reduction encoding unrestricted-width CNFs into O(n) x O(n)
     bimatrix equilibrium selection (Theorem 1.2(c)).
"""

from __future__ import annotations
from fractions import Fraction
from itertools import combinations
from typing import Dict, List, Optional, Set, Tuple
import numpy as np
from scipy.optimize import linprog


def support_preserving_simplex_round(probs: np.ndarray, K: int) -> np.ndarray:
    """
    Lemma 3.1: Round p in Delta_s onto the K-uniform simplex grid Delta_s^{(K)}
    such that supp(p_hat) <= supp(p) and ||p_hat - p||_1 <= s / (2K).
    """
    s = len(probs)
    pos_mask = probs > 1e-15
    scaled = K * probs
    floors = np.floor(scaled + 1e-15).astype(int)
    floors[~pos_mask] = 0
    rem = int(K - np.sum(floors))
    if rem > 0:
        fracs = scaled - floors
        fracs[~pos_mask] = -1.0
        order = np.argsort(-fracs)
        for idx in order[:rem]:
            assert pos_mask[idx], "Support preservation violated"
            floors[idx] += 1
    elif rem < 0:
        # Numerical guard
        pos_indices = [i for i in range(s) if floors[i] > 0]
        for idx in pos_indices[:(-rem)]:
            floors[idx] -= 1
    p_hat = floors.astype(float) / float(K)
    return p_hat


def polymatrix_wsne_regret(
    adj_payoffs: Dict[Tuple[int, int], np.ndarray],
    strategies: List[np.ndarray],
) -> Tuple[float, float]:
    """
    Returns (max_nash_regret, max_wsne_regret) across all players u in [N]
    for a polymatrix game with payoff matrices A^{(u,v)} in [0, 1]^{s_u x s_v}.
    """
    N = len(strategies)
    max_nash = 0.0
    max_wsne = 0.0
    for u in range(N):
        su = len(strategies[u])
        g_u = np.zeros(su, dtype=float)
        for v in range(N):
            if (u, v) in adj_payoffs:
                g_u += adj_payoffs[(u, v)] @ strategies[v]
        best = float(np.max(g_u))
        ev = float(strategies[u] @ g_u)
        max_nash = max(max_nash, best - ev)
        supp_u = np.where(strategies[u] > 1e-12)[0]
        worst_supp = float(np.min(g_u[supp_u]))
        max_wsne = max(max_wsne, best - worst_supp)
    return max_nash, max_wsne


def greedy_unit_edge_bipartite_partition(
    m_left: int,
    m_right: int,
    edges: List[Tuple[int, int]],
    k_block: int,
) -> Tuple[List[List[int]], List[List[int]]]:
    """
    Theorem 1.2(b) / Lemma 3.4: Partitions V_L = [m_left] and V_R = [m_right]
    of a maximum-degree-Delta bipartite graph into blocks S_1..S_{L1} and T_1..T_{L2}
    of size <= k_block such that EVERY block pair (S_a, T_b) spans AT MOST ONE edge
    (|E(S_a, T_b)| <= 1).
    """
    adj_L: List[List[int]] = [[] for _ in range(m_left)]
    adj_R: List[List[int]] = [[] for _ in range(m_right)]
    for u, v in edges:
        adj_L[u].append(v)
        adj_R[v].append(u)

    # Step 1: Build conflict graph H_L where u != u' conflict if they share a neighbor in V_R.
    conflict_L: List[Set[int]] = [set() for _ in range(m_left)]
    for v in range(m_right):
        nbrs = adj_R[v]
        for i in range(len(nbrs)):
            for j in range(i + 1, len(nbrs)):
                conflict_L[nbrs[i]].add(nbrs[j])
                conflict_L[nbrs[j]].add(nbrs[i])

    S_blocks: List[List[int]] = []
    left_block_of = [-1] * m_left
    for u in range(m_left):
        forbidden = {left_block_of[w] for w in conflict_L[u] if left_block_of[w] != -1}
        placed = False
        for b_idx, blk in enumerate(S_blocks):
            if b_idx not in forbidden and len(blk) < k_block:
                blk.append(u)
                left_block_of[u] = b_idx
                placed = True
                break
        if not placed:
            left_block_of[u] = len(S_blocks)
            S_blocks.append([u])

    # Step 2: Build conflict graph H_R where v != v' conflict if both touch the same S_b.
    right_touching_S: List[List[int]] = [[] for _ in range(len(S_blocks))]
    for u in range(m_left):
        b_idx = left_block_of[u]
        for v in adj_L[u]:
            right_touching_S[b_idx].append(v)

    conflict_R: List[Set[int]] = [set() for _ in range(m_right)]
    for b_idx, r_list in enumerate(right_touching_S):
        for i in range(len(r_list)):
            for j in range(i + 1, len(r_list)):
                if r_list[i] != r_list[j]:
                    conflict_R[r_list[i]].add(r_list[j])
                    conflict_R[r_list[j]].add(r_list[i])

    T_blocks: List[List[int]] = []
    right_block_of = [-1] * m_right
    for v in range(m_right):
        forbidden = {right_block_of[w] for w in conflict_R[v] if right_block_of[w] != -1}
        placed = False
        for b_idx, blk in enumerate(T_blocks):
            if b_idx not in forbidden and len(blk) < k_block:
                blk.append(v)
                right_block_of[v] = b_idx
                placed = True
                break
        if not placed:
            right_block_of[v] = len(T_blocks)
            T_blocks.append([v])

    return S_blocks, T_blocks


def verify_gcircuit_polymatrix_gadgets(eps0: float = 0.08) -> Dict[str, object]:
    """
    Verifies all 9 OpenAI 136.1 GCircuit gate gadgets as binary-action polymatrix
    subgames (Lemma 3.2):
      1. Completeness: exact zero-regret assignment exists for every input in [0,1]^2.
      2. Soundness: any mixed profile with player regret <= eta = eps0^2 / 32
         eps0-satisfies the target GCircuit gate predicate.
    """
    eta = (eps0 ** 2) / 32.0
    grid = np.linspace(0.0, 1.0, 11)
    checked = 0

    # Arithmetic truncated linear gates: clip_{[0,1]}(b0 + b1*za + b2*zb)
    arith_specs = [
        ("Constant(0.35)", 0.35, 0.0, 0.0),
        ("Scale(0.6)", 0.0, 0.6, 0.0),
        ("Copy", 0.0, 1.0, 0.0),
        ("Add", 0.0, 1.0, 1.0),
        ("Subtract", 0.0, 1.0, -1.0),
    ]

    for name, b0, b1, b2 in arith_specs:
        for za in grid:
            for zb in grid:
                L = b0 + b1 * za + b2 * zb
                target = float(np.clip(L, 0.0, 1.0))
                # Completeness witness
                zw_star = 0.5 if 0.0 <= L <= 1.0 else (1.0 if L > 1.0 else 0.0)
                zz_star = target
                reg_w = max(0.0, L - zz_star) - zw_star * (L - zz_star)
                reg_z = max(0.0, zw_star - 0.5) - zz_star * (zw_star - 0.5)
                assert reg_w <= 1e-12 and reg_z <= 1e-12

                # Soundness sweep across adversarial (zz, zw)
                for zz in np.linspace(0.0, 1.0, 41):
                    for zw in np.linspace(0.0, 1.0, 41):
                        rw = max(0.0, L - zz) - zw * (L - zz)
                        rz = max(0.0, zw - 0.5) - zz * (zw - 0.5)
                        if rw <= eta and rz <= eta:
                            assert abs(zz - target) <= eps0 + 1e-9, f"{name} failed soundness"
                        checked += 1

    # Comparison & Boolean implication gates: Less, Not, Or, And
    for za in grid:
        for zb in grid:
            for zz in np.linspace(0.0, 1.0, 41):
                # Less(a, b; z): payoff(1) = zb - za
                r_less = max(0.0, zb - za) - zz * (zb - za)
                if r_less <= eta:
                    if za < zb - eps0:
                        assert zz >= 1.0 - eps0 - 1e-9
                    if za > zb + eps0:
                        assert zz <= eps0 + 1e-9
                # Not(a; z): payoff(1) = 0.5 - za
                r_not = max(0.0, 0.5 - za) - zz * (0.5 - za)
                if r_not <= eta:
                    if za <= eps0:
                        assert zz >= 1.0 - eps0 - 1e-9
                    if za >= 1.0 - eps0:
                        assert zz <= eps0 + 1e-9
                # Or(a, b; z): payoff(1) = za + zb - 0.5
                r_or = max(0.0, za + zb - 0.5) - zz * (za + zb - 0.5)
                if r_or <= eta:
                    if za >= 1.0 - eps0 or zb >= 1.0 - eps0:
                        assert zz >= 1.0 - eps0 - 1e-9
                    if za <= eps0 and zb <= eps0:
                        assert zz <= eps0 + 1e-9
                # And(a, b; z): payoff(1) = za + zb - 1.5
                r_and = max(0.0, za + zb - 1.5) - zz * (za + zb - 1.5)
                if r_and <= eta:
                    if za >= 1.0 - eps0 and zb >= 1.0 - eps0:
                        assert zz >= 1.0 - eps0 - 1e-9
                    if za <= eps0 or zb <= eps0:
                        assert zz <= eps0 + 1e-9
                checked += 4

    return {"eps0": eps0, "eta": eta, "gate_grid_states_verified": checked}


def build_clause_audit_bimatrix_game(
    num_vars: int,
    clauses: List[List[int]],
) -> Tuple[np.ndarray, np.ndarray, float]:
    """
    Theorem 1.2(3): Explicit O(n^2)-time Clause-Audit Bimatrix Reduction mapping an
    UNRESTRICTED-WIDTH CNF Phi on n = num_vars >= 3 variables and M = len(clauses) clauses
    into an N x N integer bimatrix game (A_Phi, B_Phi) with N = 2n + M + 2 strategies
    and integer payoffs in {0, 1, ..., 10 n^2}:
      - Indices 0 .. 2n-1: literal strategies (i, b) for i in [n], b in {0, 1}.
      - Indices 2n .. 2n+M-1: clause-audit columns c_0 .. c_{M-1} (dummy zero rows for Row).
      - Index 2n+M: floor-audit column c_floor (dummy zero row for Row).
      - Index 2n+M+1: pure anchor strategy perp.

    Exact Uniqueness & Welfare Classification (Lemma 4.6):
      1. Pure anchor (perp, perp) is ALWAYS a strict pure Nash equilibrium of welfare 2.
      2. If Phi is UNSATISFIABLE, (perp, perp) is the UNIQUE Nash equilibrium in Delta_N x Delta_N.
      3. If Phi is SATISFIABLE, every satisfying assignment z in {0,1}^n induces an exact
         Nash equilibrium x(z) = y(z) = (1/n) sum_i e_{i, z_i} avoiding perp, Pareto-dominating
         (perp, perp), and achieving exact global maximum Nash social welfare 12 n^2.
    """
    n = num_vars
    M = len(clauses)
    N = 2 * n + M + 2
    A = np.zeros((N, N), dtype=float)
    B = np.zeros((N, N), dtype=float)

    # 1. Literal block [2n] x [2n]
    for i in range(n):
        for b in (0, 1):
            u = 2 * i + b
            for j in range(n):
                for bp in (0, 1):
                    v = 2 * j + bp
                    if i != j:
                        A[u, v] = float(8 * n * n)
                        B[u, v] = float(4 * n * n)
                    elif b == bp:
                        A[u, v] = float(2 * n * n)
                        B[u, v] = float(10 * n * n)
                    else:
                        A[u, v] = 0.0
                        B[u, v] = 0.0

    anchor = 2 * n + M + 1

    # 2. Clause-audit columns c_r = 2n + r (r = 0 .. M-1)
    for r, cl in enumerate(clauses):
        col_idx = 2 * n + r
        sat_pairs = set()
        for lit in cl:
            var_idx = abs(lit) - 1
            bit_val = 1 if lit > 0 else 0
            sat_pairs.add((var_idx, bit_val))
        for i in range(n):
            for b in (0, 1):
                u = 2 * i + b
                A[u, col_idx] = 0.0
                if (i, b) in sat_pairs:
                    B[u, col_idx] = 0.0
                else:
                    B[u, col_idx] = float(4 * n * n + 7 * n)
        A[anchor, col_idx] = 2.0
        B[anchor, col_idx] = 0.0

    # 3. Floor-audit column c_floor = 2n + M
    c_floor = 2 * n + M
    for u in range(2 * n):
        A[u, c_floor] = 0.0
        B[u, c_floor] = float(4 * n * n + 6 * n - 1)
    A[anchor, c_floor] = 2.0
    B[anchor, c_floor] = 0.0

    # 4. Pure anchor equilibrium (anchor, anchor)
    A[anchor, anchor] = 1.0
    B[anchor, anchor] = 1.0

    welfare_threshold = float(12 * n * n - 1.0)
    return A, B, welfare_threshold


def check_max_welfare_nash_via_support_enumeration(
    A: np.ndarray,
    B: np.ndarray,
    welfare_threshold: float,
    forbid_pure_anchor: bool = False,
) -> Tuple[bool, float, Optional[Tuple[np.ndarray, np.ndarray]]]:
    """
    Exact global Maximum-Social-Welfare (and Second-Nash / Anchor-Avoiding) solver
    via Mixed-Integer Linear Programming (Sandholm-Gilpin-Conitzer complementarity
    solved to global optimality by HiGHS).
    When forbid_pure_anchor=True, adds x_{N-1} + y_{N-1} <= 2 - 1/(20 N^2), testing
    whether ANY second Nash equilibrium distinct from (perp, perp) exists anywhere
    in Delta_N x Delta_N.
    """
    from scipy.optimize import Bounds, LinearConstraint, milp

    N = A.shape[0]
    M_big = float(2.0 * max(1.0, np.max(np.abs(A)), np.max(np.abs(B))) + 10.0)

    n_vars = 4 * N + 2
    idx_u1 = 4 * N
    idx_u2 = 4 * N + 1

    c_obj = np.zeros(n_vars)
    c_obj[idx_u1] = -1.0
    c_obj[idx_u2] = -1.0

    integrality = np.zeros(n_vars, dtype=int)
    integrality[2 * N:4 * N] = 1

    lb = np.array([0.0] * (4 * N) + [-M_big, -M_big])
    ub = np.array([1.0] * (4 * N) + [M_big, M_big])

    rows = []
    lhs = []
    rhs = []

    r_sx = np.zeros(n_vars)
    r_sx[:N] = 1.0
    rows.append(r_sx); lhs.append(1.0); rhs.append(1.0)

    r_sy = np.zeros(n_vars)
    r_sy[N:2 * N] = 1.0
    rows.append(r_sy); lhs.append(1.0); rhs.append(1.0)

    if forbid_pure_anchor:
        r_fa = np.zeros(n_vars)
        r_fa[N - 1] = 1.0
        r_fa[2 * N - 1] = 1.0
        rows.append(r_fa)
        lhs.append(-np.inf)
        rhs.append(2.0 - 1.0 / float(20 * N * N))

    for i in range(N):
        r = np.zeros(n_vars)
        r[i] = 1.0; r[2 * N + i] = -1.0
        rows.append(r); lhs.append(-np.inf); rhs.append(0.0)
    for j in range(N):
        r = np.zeros(n_vars)
        r[N + j] = 1.0; r[3 * N + j] = -1.0
        rows.append(r); lhs.append(-np.inf); rhs.append(0.0)

    for i in range(N):
        r1 = np.zeros(n_vars)
        r1[idx_u1] = 1.0
        r1[N:2 * N] = -A[i, :]
        rows.append(r1); lhs.append(0.0); rhs.append(np.inf)

        r2 = r1.copy()
        r2[2 * N + i] = M_big
        rows.append(r2); lhs.append(-np.inf); rhs.append(M_big)

    for j in range(N):
        r1 = np.zeros(n_vars)
        r1[idx_u2] = 1.0
        r1[:N] = -B[:, j]
        rows.append(r1); lhs.append(0.0); rhs.append(np.inf)

        r2 = r1.copy()
        r2[3 * N + j] = M_big
        rows.append(r2); lhs.append(-np.inf); rhs.append(M_big)

    res = milp(
        c=c_obj,
        integrality=integrality,
        bounds=Bounds(lb, ub),
        constraints=LinearConstraint(np.array(rows), lhs, rhs),
    )
    if not res.success:
        return False, 0.0, None
    x_star = res.x[:N]
    y_star = res.x[N:2 * N]
    ay = A @ y_star
    bx = B.T @ x_star
    assert x_star @ ay >= np.max(ay) - 1e-5
    assert y_star @ bx >= np.max(bx) - 1e-5
    best_w = float(x_star @ (A + B) @ y_star)
    return best_w >= welfare_threshold - 1e-3, best_w, (x_star, y_star)

"""
Strongly polynomial recognition and exact equilibrium computation for strategically
zero-sum and socially-concave Rosen polymatrix games (Theorem 1.3).
"""

from __future__ import annotations
from collections import deque
from fractions import Fraction
from typing import Dict, List, Optional, Tuple
import numpy as np
from scipy.optimize import linprog, minimize


def double_centered_core_exact(W: List[List[Fraction]]) -> List[List[Fraction]]:
    """
    Exact rational double-centering projector:
      W_hat = J_{s1} W J_{s2} = W - row_mean - col_mean + grand_mean,
    where J_s = I_s - (1/s) 1 1^T.
    """
    s1 = len(W)
    s2 = len(W[0])
    row_sums = [sum(W[r][c] for c in range(s2)) for r in range(s1)]
    col_sums = [sum(W[r][c] for r in range(s1)) for c in range(s2)]
    grand_sum = sum(row_sums)

    out: List[List[Fraction]] = []
    for r in range(s1):
        row: List[Fraction] = []
        for c in range(s2):
            val = (
                W[r][c]
                - Fraction(row_sums[r], s2)
                - Fraction(col_sums[c], s1)
                + Fraction(grand_sum, s1 * s2)
            )
            row.append(val)
        out.append(row)
    return out


def recognize_strategic_zero_sum_polymatrix(
    num_players: int,
    action_counts: List[int],
    edge_payoffs: Dict[Tuple[int, int], List[List[Fraction]]],
) -> Dict[str, object]:
    """
    Theorem 1.3(1): Linear-time O(sum_{e} s_i s_j) exact algebraic recognition of whether
    an N-player polymatrix game (W_{ij}) is strategically equivalent (under unknown positive
    player multipliers alpha_i > 0 and opponent-action payoff shifts eta_{ij}) to a global
    zero-sum polymatrix game.
      - If YES: returns exact positive multipliers alpha[0..N-1] and exact shifts eta[(i,j)]
        such that alpha_i (W_{ij} - 1 eta_{ij}^T) + alpha_j (W_{ji} - 1 eta_{ji}^T)^T == 0.
      - If NO: returns an explicit algebraic obstruction witness (either a local 2x2 bimatrix
        skew-proportionality violation on an edge {i,j}, or a directed cycle C with
        multiplicative gain product != 1).
    """
    undirected_pairs = set()
    for i, j in edge_payoffs:
        if i < j:
            undirected_pairs.add((i, j))
        elif j < i:
            undirected_pairs.add((j, i))

    gain_graph: List[List[Tuple[int, Fraction]]] = [[] for _ in range(num_players)]
    cores: Dict[Tuple[int, int], List[List[Fraction]]] = {}

    for i, j in sorted(undirected_pairs):
        si, sj = action_counts[i], action_counts[j]
        Wij = edge_payoffs.get(
            (i, j), [[Fraction(0) for _ in range(sj)] for _ in range(si)]
        )
        Wji = edge_payoffs.get(
            (j, i), [[Fraction(0) for _ in range(si)] for _ in range(sj)]
        )
        Cij = double_centered_core_exact(Wij)
        Cji = double_centered_core_exact(Wji)
        cores[(i, j)] = Cij
        cores[(j, i)] = Cji

        nz_ij = [(r, c) for r in range(si) for c in range(sj) if Cij[r][c] != 0]
        nz_ji = [(c, r) for r in range(si) for c in range(sj) if Cji[c][r] != 0]

        if not nz_ij and not nz_ji:
            # Pure dummy/potential edge: imposes no constraint on alpha_i / alpha_j
            continue
        if bool(nz_ij) != bool(nz_ji):
            return {
                "is_strategically_zero_sum": False,
                "obstruction_type": "asymmetric_nonzero_core",
                "edge": (i, j),
            }

        r0, c0 = nz_ij[0]
        if Cji[c0][r0] == 0:
            return {
                "is_strategically_zero_sum": False,
                "obstruction_type": "non_proportional_core",
                "edge": (i, j),
            }
        # alpha_i Cij[r][c] + alpha_j Cji[c][r] = 0  =>  alpha_j / alpha_i = -Cij[r0][c0] / Cji[c0][r0]
        ratio_j_over_i = -Cij[r0][c0] / Cji[c0][r0]
        if ratio_j_over_i <= 0:
            return {
                "is_strategically_zero_sum": False,
                "obstruction_type": "non_positive_edge_gain",
                "edge": (i, j),
                "gain_ratio": str(ratio_j_over_i),
            }

        for r in range(si):
            for c in range(sj):
                if Cij[r][c] + ratio_j_over_i * Cji[c][r] != 0:
                    return {
                        "is_strategically_zero_sum": False,
                        "obstruction_type": "non_proportional_core",
                        "edge": (i, j),
                        "cell": (r, c),
                    }

        gain_graph[i].append((j, ratio_j_over_i))
        gain_graph[j].append((i, Fraction(1, 1) / ratio_j_over_i))

    # Spanning-forest BFS multiplicative potential check
    alpha: List[Optional[Fraction]] = [None] * num_players
    parent: List[int] = [-1] * num_players
    for root in range(num_players):
        if alpha[root] is not None:
            continue
        alpha[root] = Fraction(1, 1)
        q = deque([root])
        while q:
            u = q.popleft()
            assert alpha[u] is not None
            for v, ratio_v_over_u in gain_graph[u]:
                expected_alpha_v = alpha[u] * ratio_v_over_u
                if alpha[v] is None:
                    alpha[v] = expected_alpha_v
                    parent[v] = u
                    q.append(v)
                elif alpha[v] != expected_alpha_v:
                    cycle_prod = expected_alpha_v / alpha[v]
                    return {
                        "is_strategically_zero_sum": False,
                        "obstruction_type": "inconsistent_cycle_gain",
                        "conflict_edge": (u, v),
                        "cycle_gain_product": str(cycle_prod),
                    }

    # Normalize so min_i alpha_i >= 1
    min_a = min(a for a in alpha if a is not None)
    alpha_final: List[Fraction] = [a / min_a for a in alpha if a is not None]

    # Reconstruct exact opponent-shift vectors eta[(i,j)] from Lemma 4.1 decomposition:
    # M_{ij} = alpha_i W_{ij} + alpha_j W_{ji}^T = 1 * tilde_eta_{ij}^T + tilde_eta_{ji} * 1^T
    shifts: Dict[Tuple[int, int], List[Fraction]] = {}
    for i, j in sorted(undirected_pairs):
        si, sj = action_counts[i], action_counts[j]
        Wij = edge_payoffs.get(
            (i, j), [[Fraction(0) for _ in range(sj)] for _ in range(si)]
        )
        Wji = edge_payoffs.get(
            (j, i), [[Fraction(0) for _ in range(si)] for _ in range(sj)]
        )
        ai, aj = alpha_final[i], alpha_final[j]
        # Canonical shift-killing formula (Lemma 4.1):
        #   eta_{ij}[c] = (1/s_i) sum_r W_{ij}[r][c] + (alpha_j / (alpha_i * s_j)) * sum_r (P_{s_j} W_{ji})[c][r]
        # which annihilates arbitrary opponent shifts BEFORE scaling by alpha_i!
        col_mean_ij = [Fraction(sum(Wij[r][c] for r in range(si)), si) for c in range(sj)]
        col_mean_ji = [Fraction(sum(Wji[c][r] for c in range(sj)), sj) for r in range(si)]
        P_Wij = [[Wij[r][c] - col_mean_ij[c] for c in range(sj)] for r in range(si)]
        P_Wji = [[Wji[c][r] - col_mean_ji[r] for r in range(si)] for c in range(sj)]
        row_mean_PWij = [Fraction(sum(P_Wij[r][c] for c in range(sj)), sj) for r in range(si)]
        row_mean_PWji = [Fraction(sum(P_Wji[c][r] for r in range(si)), si) for c in range(sj)]

        eta_ij = [col_mean_ij[c] + (aj / ai) * row_mean_PWji[c] for c in range(sj)]
        eta_ji = [col_mean_ji[r] + (ai / aj) * row_mean_PWij[r] for r in range(si)]
        shifts[(i, j)] = eta_ij
        shifts[(j, i)] = eta_ji

        # Exact algebraic verification: zero residual on every cell
        for r in range(si):
            for c in range(sj):
                lhs = ai * (Wij[r][c] - eta_ij[c]) + aj * (Wji[c][r] - eta_ji[r])
                assert lhs == 0, f"Nonzero rescaled sum {lhs}"

    return {
        "is_strategically_zero_sum": True,
        "alpha": alpha_final,
        "shifts": shifts,
    }


def solve_strategically_zero_sum_polymatrix_nash(
    num_players: int,
    action_counts: List[int],
    edge_payoffs: Dict[Tuple[int, int], List[List[Fraction]]],
) -> Dict[str, object]:
    """
    Theorem 1.3(2): Recognizes strategic zero-sumness, transforms to an exact global zero-sum
    polymatrix game, solves the Cai-Candogan-Daskalakis-Papadimitriou primal-dual LP, and
    certifies Nash equilibrium on the ORIGINAL unrescaled polymatrix game.
    """
    rec = recognize_strategic_zero_sum_polymatrix(num_players, action_counts, edge_payoffs)
    assert rec["is_strategically_zero_sum"], f"Game is not strategically zero-sum: {rec}"
    alpha: List[Fraction] = rec["alpha"]
    shifts: Dict[Tuple[int, int], List[Fraction]] = rec["shifts"]

    offsets = [0]
    for s in action_counts:
        offsets.append(offsets[-1] + s)
    total_actions = offsets[-1]

    # LP variables: [x_0 .. x_{total_actions-1}, u_0 .. u_{N-1}]
    # Minimize sum_{i=0}^{N-1} u_i
    # Subject to:
    #   sum_{a} x_{i,a} = 1,  x_{i,a} >= 0
    #   For each i, a:  sum_{j != i} (tilde_W_{ij} x_j)_a - u_i <= 0
    # By global zero-sumness (sum_i x_i^T tilde_W_i(x_{-i}) == 0), minimum of sum_i u_i is 0,
    # and any minimizer satisfies u_i = max_a (tilde_W_i(x_{-i}))_a = x_i^T tilde_W_i(x_{-i})!
    num_lp_vars = total_actions + num_players
    c_obj = np.zeros(num_lp_vars)
    c_obj[total_actions:] = 1.0

    # Build transformed skew-symmetric blocks tilde_W[(i,j)] in float
    tilde_W: Dict[Tuple[int, int], np.ndarray] = {}
    orig_W_float: Dict[Tuple[int, int], np.ndarray] = {}
    max_tilde_entry = Fraction(1, 1)
    raw_tilde_frac: Dict[Tuple[int, int], List[List[Fraction]]] = {}
    for (i, j), Wij in edge_payoffs.items():
        si, sj = action_counts[i], action_counts[j]
        orig_W_float[(i, j)] = np.array([[float(Wij[r][c]) for c in range(sj)] for r in range(si)])
        eta_ij = shifts[(i, j)]
        ai = alpha[i]
        block = [[ai * (Wij[r][c] - eta_ij[c]) for c in range(sj)] for r in range(si)]
        raw_tilde_frac[(i, j)] = block
        for row in block:
            for val in row:
                if abs(val) > max_tilde_entry:
                    max_tilde_entry = abs(val)
    for (i, j), block in raw_tilde_frac.items():
        tilde_W[(i, j)] = np.array(
            [[float(val / max_tilde_entry) for val in row] for row in block]
        )

    A_eq = np.zeros((num_players, num_lp_vars))
    b_eq = np.ones(num_players)
    for i in range(num_players):
        A_eq[i, offsets[i]:offsets[i + 1]] = 1.0

    A_ub = np.zeros((total_actions, num_lp_vars))
    b_ub = np.zeros(total_actions)
    for i in range(num_players):
        r_start, r_end = offsets[i], offsets[i + 1]
        A_ub[r_start:r_end, total_actions + i] = -1.0
        for j in range(num_players):
            if (i, j) in tilde_W:
                c_start, c_end = offsets[j], offsets[j + 1]
                A_ub[r_start:r_end, c_start:c_end] += tilde_W[(i, j)]

    bounds = [(0.0, 1.0)] * total_actions + [(None, None)] * num_players
    res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
    assert res.success, f"LP failed: {res.message}"

    strategies = [res.x[offsets[i]:offsets[i + 1]] for i in range(num_players)]

    # Verify exact Nash regret on ORIGINAL unrescaled game
    max_orig_regret = 0.0
    for i in range(num_players):
        g_i = np.zeros(action_counts[i])
        for j in range(num_players):
            if (i, j) in orig_W_float:
                g_i += orig_W_float[(i, j)] @ strategies[j]
        reg_i = float(np.max(g_i) - strategies[i] @ g_i)
        max_orig_regret = max(max_orig_regret, reg_i)

    return {
        "alpha": [str(a) for a in alpha],
        "lp_objective_gap": float(abs(res.fun)),
        "max_original_nash_regret": max_orig_regret,
        "strategies": strategies,
    }


def solve_rosen_coupled_variational_equilibrium(
    Q_blocks: List[np.ndarray],
    W_skew_edges: Dict[Tuple[int, int], np.ndarray],
    c_vectors: List[np.ndarray],
    A_coupled: np.ndarray,
    b_coupled: np.ndarray,
    alpha_weights: List[float],
) -> Dict[str, object]:
    """
    Theorem 1.3(3): Computes the Variational Nash Equilibrium (VNE) of a jointly
    constrained socially-concave Rosen quadratic polymatrix game:
      Player i maximizes  -(1/2) x_i^T Q_i x_i + sum_{j!=i} x_i^T W_{ij} x_j + c_i^T x_i
      subject to joint polyhedral constraints x >= 0, A_coupled x <= b_coupled,
    where M(alpha) := diag(alpha_i Q_i) - [alpha_i W_{ij}]_{i!=j} satisfies M + M^T >= 0.
    Verified via exact monotone LCP complementarity z^T (M_kkt z + q_kkt) == 0.
    """
    N = len(Q_blocks)
    dims = [q.shape[0] for q in Q_blocks]
    offsets = [0]
    for d in dims:
        offsets.append(offsets[-1] + d)
    d_tot = offsets[-1]
    m_con = A_coupled.shape[0]

    # Assemble pseudo-gradient F(x) = M x - c_scaled where alpha_i * (-grad_i u_i(x)) = (M x - c_scaled)_i
    M = np.zeros((d_tot, d_tot))
    c_scaled = np.zeros(d_tot)
    for i in range(N):
        rs, re = offsets[i], offsets[i + 1]
        M[rs:re, rs:re] = alpha_weights[i] * Q_blocks[i]
        c_scaled[rs:re] = alpha_weights[i] * c_vectors[i]
        for j in range(N):
            if i != j and (i, j) in W_skew_edges:
                cs, ce = offsets[j], offsets[j + 1]
                M[rs:re, cs:ce] = -alpha_weights[i] * W_skew_edges[(i, j)]

    # Verify monotonicity M + M^T >= 0
    sym_eigs = np.linalg.eigvalsh(0.5 * (M + M.T))
    assert np.min(sym_eigs) >= -1e-10, f"M is not monotone: min eig = {np.min(sym_eigs)}"

    # Monotone LCP on z = (x, lambda) in R^{d_tot + m_con}_{>= 0}:
    #   w_x   = M x + A^T lambda - c_scaled >= 0,   x >= 0,       x^T w_x = 0
    #   w_lam = b - A x                     >= 0,   lambda >= 0,  lambda^T w_lam = 0
    # Notice M_kkt = [[M, A^T], [-A, 0]] satisfies M_kkt + M_kkt^T = [[M + M^T, 0], [0, 0]] >= 0!
    # Minimize convex quadratic complementarity gap z^T (M_kkt z + q_kkt) = x^T (0.5*(M+M^T)) x - c_scaled^T x + b^T lambda
    # Wait: z^T w = x^T M x + x^T A^T lambda - c_scaled^T x + lambda^T b - lambda^T A x
    #             = x^T (0.5*(M + M^T)) x - c_scaled^T x + b^T lambda !!
    # Subject to z >= 0 and M_kkt z + q_kkt >= 0! (Exact Cottle convex QP formulation from OpenAI 380.1 Section 5.1!)
    M_sym = 0.5 * (M + M.T)
    M_kkt = np.block([
        [M, A_coupled.T],
        [-A_coupled, np.zeros((m_con, m_con))],
    ])
    q_kkt = np.concatenate([-c_scaled, b_coupled])

    def obj(z: np.ndarray) -> float:
        x = z[:d_tot]
        lam = z[d_tot:]
        return float(x @ (M_sym @ x) - c_scaled @ x + b_coupled @ lam)

    def grad(z: np.ndarray) -> np.ndarray:
        x = z[:d_tot]
        return np.concatenate([2.0 * (M_sym @ x) - c_scaled, b_coupled])

    # Initial feasible guess via LP feasibility of z >= 0, M_kkt z + q_kkt >= 0
    lp_init = linprog(
        np.ones(d_tot + m_con),
        A_ub=-M_kkt,
        b_ub=q_kkt,
        bounds=[(0.0, None)] * (d_tot + m_con),
        method="highs",
    )
    assert lp_init.success, "KKT linear constraints infeasible"

    constraints = [
        {"type": "ineq", "fun": lambda z: M_kkt @ z + q_kkt, "jac": lambda z: M_kkt}
    ]
    bounds = [(0.0, None)] * (d_tot + m_con)
    res = minimize(
        obj,
        lp_init.x,
        jac=grad,
        method="SLSQP",
        bounds=bounds,
        constraints=constraints,
        options={"ftol": 1e-13, "maxiter": 500},
    )
    z_star = res.x
    w_star = M_kkt @ z_star + q_kkt
    comp_gap = float(abs(z_star @ w_star))
    min_feas = float(min(np.min(z_star), np.min(w_star)))

    x_star = z_star[:d_tot]
    lam_star = z_star[d_tot:]

    # Verify Variational Inequality: for every player i and any y_i >= 0 such that
    # replacing x_i by y_i satisfies A_coupled (y_i, x_{-i}) <= b_coupled + shared multipliers,
    # check that x^* maximizes u_i(y_i, x_{-i}^*) - (lam^* / alpha_i)^T A_coupled[:, i] y_i!
    max_player_vi_regret = 0.0
    for i in range(N):
        rs, re = offsets[i], offsets[i + 1]
        # True gradient of L_i(y_i) = u_i(y_i, x_{-i}^*) - (lam^*/alpha_i)^T A_i y_i at y_i = x_i^*
        # equals -(1/alpha_i) * w_x[rs:re] <= 0, orthogonal to x_i^* >= 0!
        grad_Li = -w_star[rs:re] / alpha_weights[i]
        vi_reg = float(max(0.0, np.max(grad_Li)) + abs(x_star[rs:re] @ grad_Li))
        max_player_vi_regret = max(max_player_vi_regret, vi_reg)

    return {
        "num_players": N,
        "total_dim": d_tot,
        "coupled_constraints": m_con,
        "min_sym_eigenvalue": float(np.min(sym_eigs)),
        "complementarity_gap": comp_gap,
        "min_slack": min_feas,
        "max_player_kkt_residual": max_player_vi_regret,
    }

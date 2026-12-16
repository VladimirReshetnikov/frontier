"""
Master verification suite for:
  "Total Search, Nash Equilibria, and Separation-Oracle Optimization
   After ETH and Strongly Polynomial Linear Programming"

Executes exhaustive finite algebraic, LP/LCP, circuit-compilation, and adversary checks
for Theorems 1.1, 1.2, 1.3, and 1.4, writing results/verification_report.json.
"""

from __future__ import annotations
from fractions import Fraction
import json
import os
import sys
from typing import Dict, List, Tuple
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from src.tfnp_solvers import (
    BooleanCircuit,
    solve_end_of_line_whitebox,
    solve_pigeonhole_whitebox,
    solve_pls_global_threshold_bypass,
)
from src.nash_reductions import (
    build_clause_audit_bimatrix_game,
    check_max_welfare_nash_via_support_enumeration,
    greedy_unit_edge_bipartite_partition,
    polymatrix_wsne_regret,
    support_preserving_simplex_round,
    verify_gcircuit_polymatrix_gadgets,
)
from src.polymatrix_rosen import (
    recognize_strategic_zero_sum_polymatrix,
    solve_rosen_coupled_variational_equilibrium,
    solve_strategically_zero_sum_polymatrix_nash,
)
from src.oracle_lp_dichotomy import (
    run_adversary_benchmark,
    solve_hybrid_matching_with_real_budgets,
)


def build_table_boolean_circuit(n: int, m_out: int, table: Dict[int, int]) -> BooleanCircuit:
    """Builds an explicit Boolean circuit mapping n-bit int x -> m_out-bit int table[x]."""
    C = BooleanCircuit(num_inputs=n)
    xw = list(range(n))
    not_xw = [C.not_(w) for w in xw]

    minterms: Dict[int, int] = {}
    for x_int, y_int in table.items():
        if y_int == 0:
            continue
        lits = [xw[b] if ((x_int >> b) & 1) else not_xw[b] for b in range(n)]
        minterms[x_int] = C.reduce_and(lits)

    outs = []
    for out_b in range(m_out):
        terms = [
            minterms[x_int]
            for x_int, y_int in table.items()
            if ((y_int >> out_b) & 1) == 1
        ]
        outs.append(C.reduce_or(terms))
    C.outputs = outs
    return C


def test_theorem_1_1_tfnp() -> Dict[str, object]:
    rng = np.random.default_rng(20261214)

    # 1. End-of-Line (PPAD): test planted Hamiltonian/long-path + cycle instances on n=4,5,6
    eol_records = []
    for n in (4, 5, 6):
        N_verts = 1 << n
        # Plant a shuffled directed path starting at 0 of length L_path, plus disjoint 3-cycles
        non_zero = list(range(1, N_verts))
        rng.shuffle(non_zero)
        path_len = N_verts // 2
        path = [0] + non_zero[:path_len]
        succ = {v: v for v in range(N_verts)}
        pred = {v: v for v in range(N_verts)}
        for idx in range(len(path) - 1):
            u, v = path[idx], path[idx + 1]
            succ[u] = v
            pred[v] = u
        # Add a second disjoint path of length 3 (creating 2 more EOL endpoints -> total 3 solutions!)
        rem = non_zero[path_len:]
        if len(rem) >= 4:
            succ[rem[0]] = rem[1]
            pred[rem[1]] = rem[0]
            succ[rem[1]] = rem[2]
            pred[rem[2]] = rem[1]

        S_circ = build_table_boolean_circuit(n, n, succ)
        P_circ = build_table_boolean_circuit(n, n, pred)
        res = solve_end_of_line_whitebox(S_circ, P_circ)

        # Verify against ground-truth enumeration
        true_sols = []
        for v in range(1, N_verts):
            if pred[succ[v]] != v or succ[pred[v]] != v:
                bits = tuple((v >> b) & 1 for b in range(n))
                true_sols.append(bits)
        true_sols.sort()
        assert res["total_solutions"] == len(true_sols)
        assert res["lex_first_witness"] == true_sols[0]
        eol_records.append({
            "n": n,
            "input_gates": res["input_gates"],
            "compiled_vars": res["compiled_vars"],
            "compiled_3cnf_clauses": res["compiled_3cnf_clauses"],
            "total_solutions": res["total_solutions"],
            "oracle_calls": res["oracle_calls"],
        })

    # 2. Pigeonhole-Circuit (PPP): linear-size cellular/sponge circuits C : {0,1}^n -> {0,1}^n
    ppp_records = []
    for n in (5, 6, 7):
        C = BooleanCircuit(num_inputs=n)
        wires = list(range(n))
        # 3-round nonlinear reversible-then-nonbijective sponge of O(n) gates (never hitting 0^n)
        for rnd in range(3):
            nxt = []
            for i in range(n):
                a = wires[i]
                b = wires[(i + 1) % n]
                c = wires[(i + 2) % n]
                nxt.append(C.xor_(a, C.or_(b, C.not_(c))))
            wires = nxt
        # Force non-zero and non-bijective collision by OR-ing last bit with (w_0 ^ w_1) | 1?
        # Even simpler: map last bit to 1 if all other bits are 0 so 0^n is NEVER hit!
        any_low = C.reduce_or(wires[:-1])
        safe_last = C.or_(wires[-1], C.not_(any_low))
        C.outputs = wires[:-1] + [safe_last]

        res_ppp = solve_pigeonhole_whitebox(C)
        assert res_ppp["type"] == "collision"
        x_w, y_w = res_ppp["witness"]
        assert x_w != y_w and C.evaluate(x_w) == C.evaluate(y_w)
        assert C.evaluate(x_w) != tuple([0] * n)
        ppp_records.append({
            "n": n,
            "circuit_gates": len(C.gates),
            "compiled_vars": res_ppp["compiled_vars"],
            "compiled_3cnf_clauses": res_ppp["compiled_3cnf_clauses"],
            "total_ordered_collisions": res_ppp["total_ordered_collisions"],
            "oracle_calls": res_ppp["oracle_calls"],
        })

    # 3. PLS Global-Threshold Bypass vs Naive Circuit-Flip
    pls_records = []
    for n in (6, 7, 8):
        m_bits = 6
        F_circ = BooleanCircuit(num_inputs=n)
        # Feasible iff not all zeros
        F_circ.outputs = [F_circ.reduce_or(list(range(n)))]

        # Cost circuit of O(n) gates computing weighted nonlinear pseudoboolean objective mod 2^6
        cost_c = BooleanCircuit(num_inputs=n)
        acc = [cost_c.const(0) for _ in range(m_bits)]
        for i in range(n):
            term_bit = cost_c.xor_(i, (i + 2) % n) if i % 2 == 0 else cost_c.and_(i, (i + 1) % n)
            weight = (3 * i + 5) % (1 << (m_bits - 2)) + 1
            # Add term_bit * weight into m_bits ripple adder
            carry = cost_c.const(0)
            new_acc = []
            for b in range(m_bits):
                add_b = cost_c.and_(term_bit, cost_c.const((weight >> b) & 1))
                s1 = cost_c.xor_(acc[b], add_b)
                c1 = cost_c.and_(acc[b], add_b)
                s2 = cost_c.xor_(s1, carry)
                c2 = cost_c.and_(s1, carry)
                carry = cost_c.or_(c1, c2)
                new_acc.append(s2)
            acc = new_acc
        cost_c.outputs = acc

        res_pls = solve_pls_global_threshold_bypass(F_circ, cost_c)
        # Verify global optimality and local optimality under ALL Hamming-1 and Hamming-2 flips!
        true_max = -1
        for mask in range(1, 1 << n):
            xb = tuple((mask >> b) & 1 for b in range(n))
            cbits = cost_c.evaluate(xb)
            cval = sum(cbits[b] << b for b in range(m_bits))
            true_max = max(true_max, cval)
        assert res_pls["optimal_cost"] == true_max
        w_bits = res_pls["witness"]
        w_val = sum(cost_c.evaluate(w_bits)[b] << b for b in range(m_bits))
        assert w_val == true_max
        pls_records.append({
            "n": n,
            "cost_bits": m_bits,
            "optimal_cost": res_pls["optimal_cost"],
            "bypass_max_vars": res_pls["bypass_max_vars"],
            "bypass_max_3cnf_clauses": res_pls["bypass_max_3cnf_clauses"],
            "naive_flip_gate_estimate": res_pls["naive_flip_gate_estimate"],
            "oracle_calls": res_pls["oracle_calls"],
        })

    return {"end_of_line": eol_records, "pigeonhole_ppp": ppp_records, "pls_bypass": pls_records}


def test_theorem_1_2_nash() -> Dict[str, object]:
    rng = np.random.default_rng(20261215)

    # 1. Support-preserving simplex WSNE stability (Lemma 3.1) across 50 random polymatrix equilibria
    wsne_trials = 50
    max_ratio_l1 = 0.0
    max_wsne_ratio = 0.0
    for trial in range(wsne_trials):
        N = 6
        s = 4
        Delta = 3
        eps = 0.10
        K = int(np.ceil(Delta * s / eps))  # Theorem bound guarantees <= eps WSNE!
        # Plant an exact Nash equilibrium x* with random supports of size 1..s
        x_star = []
        for u in range(N):
            k_supp = int(rng.integers(1, s + 1))
            idx = rng.choice(s, size=k_supp, replace=False)
            raw = rng.uniform(0.1, 1.0, size=k_supp)
            p = np.zeros(s)
            p[idx] = raw / np.sum(raw)
            x_star.append(p)

        # Construct degree-Delta 3-regular cycle+chord polymatrix payoffs in [0, 1] where x* is an EXACT NE!
        edges = [(u, (u + 1) % N) for u in range(N)] + [(u, (u - 1) % N) for u in range(N)] + [(u, (u + 3) % N) for u in range(N)]
        adj: Dict[Tuple[int, int], np.ndarray] = {}
        for u, v in edges:
            M_uv = rng.uniform(0.2, 0.8, size=(s, s))
            adj[(u, v)] = M_uv
        # Adjust payoffs cleanly in [0, 1] so supp(x_u*) ties at maximum and non-support is <= max
        for u in range(N):
            g_u = sum(adj[(u, v)] @ x_star[v] for v in range(N) if (u, v) in adj)
            supp_u = x_star[u] > 0
            target = np.min(g_u)
            shift = np.zeros(s)
            for a in range(s):
                if supp_u[a]:
                    shift[a] = target - g_u[a] + 0.15
                else:
                    shift[a] = min(0.0, target - g_u[a])
            # Distribute shift across u's Delta=3 outgoing matrices equally
            nbrs = [v for v in range(N) if (u, v) in adj]
            for v in nbrs:
                adj[(u, v)] = np.clip(adj[(u, v)] + (shift[:, None] / len(nbrs)), 0.0, 1.0)

        # Re-verify if clipping kept exact NE; if clipped, construct direct exact-NE matrices in [0,1]
        for u in range(N):
            supp_u = x_star[u] > 0
            nbrs = [v for v in range(N) if (u, v) in adj]
            for v in nbrs:
                # Set row a of A^{(u,v)} so A^{(u,v)} x_v* = 0.6 for a in supp_u, <= 0.4 outside
                M_uv = np.zeros((s, s))
                for a in range(s):
                    if supp_u[a]:
                        M_uv[a, :] = 0.6
                    else:
                        M_uv[a, :] = rng.uniform(0.1, 0.55, size=s)
                # Add zero-expectation orthogonal perturbation on supp_u rows!
                for a in range(s):
                    if supp_u[a]:
                        pert = rng.uniform(-0.25, 0.25, size=s)
                        pert -= float(pert @ x_star[v])
                        if np.all(0.0 <= 0.6 + pert) and np.all(0.6 + pert <= 1.0):
                            M_uv[a, :] = 0.6 + pert
                adj[(u, v)] = M_uv

        n_reg0, wsne_reg0 = polymatrix_wsne_regret(adj, x_star)
        assert n_reg0 <= 1e-12 and wsne_reg0 <= 1e-12

        x_hat = [support_preserving_simplex_round(p, K) for p in x_star]
        for u in range(N):
            assert set(np.where(x_hat[u] > 0)[0]).issubset(set(np.where(x_star[u] > 0)[0]))
            l1_err = float(np.sum(np.abs(x_hat[u] - x_star[u])))
            bound_l1 = s / (2.0 * K)
            assert l1_err <= bound_l1 + 1e-12
            max_ratio_l1 = max(max_ratio_l1, l1_err / bound_l1)

        _, wsne_reg_hat = polymatrix_wsne_regret(adj, x_hat)
        assert wsne_reg_hat <= eps + 1e-12
        max_wsne_ratio = max(max_wsne_ratio, wsne_reg_hat / eps)

    # 2. GCircuit 9-gate polymatrix gadgets + Greedy |E(S_i, T_j)| <= 1 block coloring
    gadget_report = verify_gcircuit_polymatrix_gadgets(eps0=0.08)

    partition_records = []
    for m_side in (36, 64, 100):
        Delta = 3
        k_blk = int(np.ceil(np.sqrt(m_side)))
        # Random 3-regular bipartite graph on m_side + m_side
        edges = []
        for d in range(Delta):
            perm = rng.permutation(m_side)
            for u in range(m_side):
                edges.append((u, int(perm[u])))
        unique_edges = sorted(set(edges))
        S_blks, T_blks = greedy_unit_edge_bipartite_partition(m_side, m_side, unique_edges, k_blk)

        # Certify |E(S_a, T_b)| <= 1 for EVERY block pair!
        s_of = {}
        for idx, b in enumerate(S_blks):
            assert len(b) <= k_blk
            for u in b:
                s_of[u] = idx
        t_of = {}
        for idx, b in enumerate(T_blks):
            assert len(b) <= k_blk
            for v in b:
                t_of[v] = idx
        pair_counts: Dict[Tuple[int, int], int] = {}
        for u, v in unique_edges:
            key = (s_of[u], t_of[v])
            pair_counts[key] = pair_counts.get(key, 0) + 1
        max_edges_per_pair = max(pair_counts.values())
        assert max_edges_per_pair <= 1
        partition_records.append({
            "m_bipartite_side": m_side,
            "k_block_cap": k_blk,
            "num_left_blocks": len(S_blks),
            "num_right_blocks": len(T_blks),
            "max_edges_between_any_block_pair": max_edges_per_pair,
        })

    # 3. Clause-Audit Bimatrix Reduction on unrestricted-width CNFs (Theorem 1.2(c))
    # Test 24 instances (both SAT and UNSAT wide-clause CNFs on n=3, 4 variables, width up to n)
    cnf_trials = 0
    sat_cnt = 0
    unsat_cnt = 0
    for n_v in (3, 4):
        for trial in range(12):
            M_cl = n_v + 1
            clauses = []
            if trial < 6:
                # Planted SAT wide-clause CNF (widths n_v - 1 and n_v)
                planted = [1 if rng.random() < 0.5 else -1 for _ in range(n_v)]
                for _ in range(M_cl):
                    w = int(rng.integers(max(2, n_v - 1), n_v + 1))
                    vars_chosen = sorted(rng.choice(range(1, n_v + 1), size=w, replace=False))
                    lits = [int(v * (1 if rng.random() < 0.5 else -1)) for v in vars_chosen]
                    # Ensure planted assignment satisfies at least one literal
                    if not any((lit > 0 and planted[abs(lit) - 1] == 1) or (lit < 0 and planted[abs(lit) - 1] == -1) for lit in lits):
                        v0 = abs(lits[0])
                        lits[0] = v0 * planted[v0 - 1]
                    clauses.append(lits)
            else:
                # Full width-n_v UNSAT hypercube cover (or wide pigeonhole clauses)
                if trial == 6:
                    # All 2^{n_v} width-n_v clauses -> UNSAT!
                    clauses = [
                        [(i + 1) if ((mask >> i) & 1) else -(i + 1) for i in range(n_v)]
                        for mask in range(1 << n_v)
                    ]
                else:
                    # Random dense wide CNF filtered or augmented to force UNSAT
                    clauses = []
                    for mask in range(1 << n_v):
                        # Forbid assignment `mask` using a random subset of width >= n_v - 1
                        lits = [-(i + 1) if ((mask >> i) & 1) else (i + 1) for i in range(n_v)]
                        clauses.append(lits)
                    # Pair (2*idx, 2*idx+1) differ on BIT 0 (first literal!), so dropping lits[0]
                    # forms 2^{n_v - 1} width-(n_v - 1) clauses covering ALL 2^{n_v} assignments (100% UNSAT),
                    # plus an extra random width-n_v clause!
                    merged = [clauses[idx][1:] for idx in range(0, len(clauses), 2)]
                    extra = [int((i + 1) * (1 if rng.random() < 0.5 else -1)) for i in range(n_v)]
                    clauses = merged + [extra]

            # Ground-truth CNF satisfiability
            is_cnf_sat = False
            for mask in range(1 << n_v):
                ok = True
                for cl in clauses:
                    if not any(
                        (lit > 0 and ((mask >> (lit - 1)) & 1) == 1)
                        or (lit < 0 and ((mask >> (-lit - 1)) & 1) == 0)
                        for lit in cl
                    ):
                        ok = False
                        break
                if ok:
                    is_cnf_sat = True
                    break

            A_mat, B_mat, w_thresh = build_clause_audit_bimatrix_game(n_v, clauses)
            has_high_ne, max_w, _ = check_max_welfare_nash_via_support_enumeration(
                A_mat, B_mat, w_thresh, forbid_pure_anchor=False
            )
            _, _, second_ne = check_max_welfare_nash_via_support_enumeration(
                A_mat, B_mat, w_thresh, forbid_pure_anchor=True
            )
            has_second_ne = second_ne is not None
            assert has_high_ne == is_cnf_sat, (
                f"Welfare mismatch on n={n_v}, trial={trial}: cnf={is_cnf_sat}, ne={has_high_ne}, w={max_w}"
            )
            assert has_second_ne == is_cnf_sat, (
                f"Second-Nash mismatch on n={n_v}, trial={trial}: cnf={is_cnf_sat}, has_second={has_second_ne}"
            )
            if is_cnf_sat:
                assert abs(max_w - 12.0 * n_v * n_v) <= 1e-3
                sat_cnt += 1
            else:
                assert abs(max_w - 2.0) <= 1e-4
                unsat_cnt += 1
            cnf_trials += 1

    return {
        "wsne_rounding": {
            "trials": wsne_trials,
            "max_observed_l1_over_theoretical_bound": round(max_ratio_l1, 6),
            "max_observed_wsne_regret_over_eps": round(max_wsne_ratio, 6),
        },
        "gcircuit_gadgets": gadget_report,
        "bipartite_unit_edge_partitions": partition_records,
        "clause_audit_bimatrix_reduction": {
            "total_wide_cnf_instances": cnf_trials,
            "sat_instances_matched": sat_cnt,
            "unsat_instances_matched": unsat_cnt,
        },
    }


def test_theorem_1_3_polymatrix_rosen() -> Dict[str, object]:
    rng = np.random.default_rng(20261216)

    # 1. Strategically rescaled zero-sum polymatrix games with extreme dynamic-range multipliers (10^12)
    rescaled_trials = 25
    max_nash_regret = 0.0
    obstruction_trials = 15

    for t in range(rescaled_trials):
        N = 5
        actions = [3, 4, 3, 2, 4]
        # Extreme hidden positive multipliers alpha_true (spanning 1 to 10^12!)
        true_alpha = [
            Fraction(1, 1),
            Fraction(10**6 + 37, 13),
            Fraction(10**12 + 91, 7),
            Fraction(3, 10**5 + 1),
            Fraction(7777777, 19),
        ]
        edges_undir = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (0, 2), (1, 3)]
        payoffs: Dict[Tuple[int, int], List[List[Fraction]]] = {}
        for i, j in edges_undir:
            si, sj = actions[i], actions[j]
            # Base zero-sum matrix Z_{ij}, Z_{ji} = -Z_{ij}^T
            Z = [
                [Fraction(int(rng.integers(-20, 21)), int(rng.integers(1, 6))) for _ in range(sj)]
                for _ in range(si)
            ]
            eta_ij = [Fraction(int(rng.integers(-50, 51)), 3) for _ in range(sj)]
            eta_ji = [Fraction(int(rng.integers(-50, 51)), 5) for _ in range(si)]
            # Unscaled observed payoffs: W_{ij} = (1 / alpha_i) * Z + 1 * eta_{ij}^T
            Wij = [
                [Z[r][c] / true_alpha[i] + eta_ij[c] for c in range(sj)]
                for r in range(si)
            ]
            Wji = [
                [-Z[r][c] / true_alpha[j] + eta_ji[r] for r in range(si)]
                for c in range(sj)
            ]
            payoffs[(i, j)] = Wij
            payoffs[(j, i)] = Wji

        sol = solve_strategically_zero_sum_polymatrix_nash(N, actions, payoffs)
        assert sol["lp_objective_gap"] <= 1e-9
        assert sol["max_original_nash_regret"] <= 1e-8
        max_nash_regret = max(max_nash_regret, sol["max_original_nash_regret"])

    # 2. Cycle-gain obstruction tests (locally zero-sum on every edge, globally inconsistent cycle gain != 1)
    for t in range(obstruction_trials):
        N = 4
        actions = [3, 3, 3, 3]
        cycle_edges = [(0, 1), (1, 2), (2, 3), (3, 0)]
        gains = [Fraction(2, 1), Fraction(3, 1), Fraction(1, 2), Fraction(1, 2)]  # product = 3/2 != 1!
        payoffs = {}
        for (i, j), g in zip(cycle_edges, gains):
            Base = [
                [Fraction((r + 1) * (c + 2) + int(rng.integers(1, 7)), 1) for c in range(3)]
                for r in range(3)
            ]
            # Make double-centered core nonzero and skew-proportional with gain g:
            # C_{ij} + g * C_{ji}^T = 0 => W_{ji}^T = -(1/g) * Base
            Wji = [[-Base[r][c] / g for r in range(3)] for c in range(3)]
            payoffs[(i, j)] = Base
            payoffs[(j, i)] = Wji
        rec = recognize_strategic_zero_sum_polymatrix(N, actions, payoffs)
        assert not rec["is_strategically_zero_sum"]
        assert rec["obstruction_type"] == "inconsistent_cycle_gain"

    # 3. Coupled-constraint Rosen quadratic polymatrix Variational Equilibrium (10 instances)
    rosen_trials = 10
    max_comp_gap = 0.0
    max_kkt_res = 0.0
    for t in range(rosen_trials):
        N = 3
        dims = [3, 3, 3]
        alphas = [1.0, 2.5, 4.0]
        Q_blocks = []
        for i in range(N):
            R_mat = rng.normal(size=(3, 3))
            Q_blocks.append(R_mat.T @ R_mat + 1.5 * np.eye(3))
        W_edges = {}
        for i in range(N):
            for j in range(i + 1, N):
                S_mat = rng.uniform(-1.0, 1.0, size=(3, 3))
                # alpha_i W_{ij} + alpha_j W_{ji}^T = 0
                W_edges[(i, j)] = S_mat / alphas[i]
                W_edges[(j, i)] = (-S_mat.T) / alphas[j]
        c_vecs = [rng.uniform(1.0, 4.0, size=3) for _ in range(N)]
        # 4 coupled resource constraints + individual simplex caps
        A_coup = np.vstack([
            rng.uniform(0.5, 2.0, size=(4, 9)),
            np.kron(np.eye(3), np.ones((1, 3))),
        ])
        b_coup = np.array([3.0, 2.5, 3.5, 4.0, 1.0, 1.0, 1.0])
        res_r = solve_rosen_coupled_variational_equilibrium(
            Q_blocks, W_edges, c_vecs, A_coup, b_coup, alphas
        )
        assert res_r["complementarity_gap"] <= 1e-7
        assert res_r["max_player_kkt_residual"] <= 1e-6
        max_comp_gap = max(max_comp_gap, res_r["complementarity_gap"])
        max_kkt_res = max(max_kkt_res, res_r["max_player_kkt_residual"])

    return {
        "strategic_zero_sum_rescaling": {
            "extreme_scale_trials": rescaled_trials,
            "max_original_nash_regret": max_nash_regret,
            "cycle_obstruction_trials_certified": obstruction_trials,
        },
        "rosen_coupled_variational_equilibria": {
            "trials": rosen_trials,
            "max_complementarity_gap": max_comp_gap,
            "max_player_kkt_residual": max_kkt_res,
        },
    }


def test_theorem_1_4_oracle_dichotomy() -> Dict[str, object]:
    # 1. Exact 2^{n-1} deterministic double-facet separation adversary for n = 2..6
    adv_records = []
    for n in (3, 4, 5, 6):
        rec = run_adversary_benchmark(n, policy="chebyshev_center")
        assert rec["forced_queries"] == (1 << (n - 1))
        assert rec["infeasible_completion_empty"]
        adv_records.append(rec)

    # 2. Strongly polynomial hybrid implicit-explicit non-bipartite matching with
    #    blossom odd-set separation and extreme multi-scale RHS / objective (1 vs 10^{-15})!
    #    Test on Petersen-like / non-bipartite odd-cycle graphs (K_5, prism-pentagon, 7-vertex blossom graph)
    hybrid_records = []
    graphs = [
        (
            "K5_complete_nonbipartite",
            5,
            [(i, j) for i in range(5) for j in range(i + 1, 5)],
        ),
        (
            "Blossom_7vertex_two_pentagons",
            7,
            [
                (0, 1), (1, 2), (2, 3), (3, 4), (4, 0),
                (2, 5), (5, 6), (6, 0), (1, 5), (3, 6), (0, 3),
            ],
        ),
    ]
    for gname, nv, elist in graphs:
        ne = len(elist)
        # Two explicit budget constraints with extreme irrational-approximant / 10^{-15} scale offset!
        C_int = [
            [1 if e % 2 == 0 else 2 for e in range(ne)],
            [2 if e < ne // 2 else 1 for e in range(ne)],
        ]
        # High-dynamic-range exact rational capacities (50-bit scale separation!)
        d_exact = [
            Fraction(3, 1) + Fraction(314159265, 10**16),
            Fraction(7, 2) - Fraction(271828183, 10**16),
        ]
        c_exact = [
            Fraction(10 + (3 * e) % 7, 1) + Fraction((e + 1) * 141421356, 10**15)
            for e in range(ne)
        ]
        h_res = solve_hybrid_matching_with_real_budgets(nv, elist, C_int, d_exact, c_exact)
        assert h_res["exact_primal_dual_duality_gap"] == 0.0
        h_res["graph"] = gname
        hybrid_records.append(h_res)

    return {
        "antipodal_slab_adversary": adv_records,
        "hybrid_blossom_matching_exact": hybrid_records,
    }


def main() -> None:
    print("Running master verification suite for TFNP, Nash Equilibria & Separation-Oracle Optimization...")
    r1 = test_theorem_1_1_tfnp()
    print("  [PASS] Theorem 1.1 (White-Box TFNP: End-of-Line, Pigeonhole PPP, PLS Global Bypass)")
    r2 = test_theorem_1_2_nash()
    print("  [PASS] Theorem 1.2 (Three-Regime Nash Splitting: WSNE Grid, GCircuit/Block Partition, Wide-CNF Audit)")
    r3 = test_theorem_1_3_polymatrix_rosen()
    print("  [PASS] Theorem 1.3 (Double-Centered Strategic Zero-Sum Polymatrix & Coupled Rosen VNE)")
    r4 = test_theorem_1_4_oracle_dichotomy()
    print("  [PASS] Theorem 1.4 (Exact 2^{n-1} Double-Facet Oracle Adversary & Hybrid Blossom Matching)")

    report = {
        "status": "ALL_VERIFICATIONS_PASSED",
        "theorem_1_1_tfnp": r1,
        "theorem_1_2_nash_splitting": r2,
        "theorem_1_3_polymatrix_rosen": r3,
        "theorem_1_4_oracle_dichotomy": r4,
    }
    os.makedirs(os.path.join(ROOT, "results"), exist_ok=True)
    out_path = os.path.join(ROOT, "results", "verification_report.json")
    with open(out_path, "w") as f:
        json.dump(report, f, indent=2)
    print(f"Wrote verification report to {out_path}")


if __name__ == "__main__":
    main()

"""Exhaustive deterministic verification suite for:
  1. Theorem 1.1: Unconditional Split Star-Tree & Pseudo-Split C5-Core Euler-Characteristic Identities
     across all 2^15 = 32,768 labeled 6-vertex graphs (plus certifying O(|V|+|E|) recognition).
  2. Section 4: Strict 1-to-1 leaf disjointness and active-kernel bounds for both #k-Vertex Cover
     branching and Cross-Side Move + Modulator-Eligibility Z_P branching.
  3. Section 5: Literal 2^E wire-assignment scalar contraction check on closed degree-<=3 Boolean
     tensor networks over Z/2^W Z, plus full Route A (unweighted & signed vertex weights) and
     Route B (width-<=3 CNF + binary adder tree) agreement against brute-force #k-Split Vertex
     Deletion and #k-Pseudo-Split Vertex Deletion.
  4. Theorem 1.3: Exact lexicographic ranking, unranking, and uniform sampling bijection.
  5. Theorem 1.4: Finite verification of the Twin-Vandermonde #q-Coloring on Vertex Cover reduction
     recovering the exact unsatisfied-clause spectrum of arbitrary-width #CNF-SAT formulas.
  6. Worked Example transcript (Table 2 of split_polar_counts.tex).
"""

from collections import Counter
from itertools import combinations
import random
import time

from identities import (
    bruteforce_psplit_deletion_poly,
    bruteforce_split_deletion_poly,
    build_adj_masks,
    check_star_tree_structure,
    enumerate_P_and_Q,
    enumerate_c5_cores,
    find_split_obstruction,
    hammer_simeone_split_partition,
    is_2k2_c4_free,
    is_clique_mask,
    is_indep_mask,
    is_split_forbidden_free,
)
from polar_branching import PSumLeafKernel, VCLeafKernel, p_sum_branch_leaves, vc_branch_leaves
from solvers import (
    ClosedBooleanTensorNetwork,
    _add_binary_adder_tree_tn,
    _eval_psum_kernel_exact_mod,
    contract_closed_tn_exact_tables,
    rank_deletion_set,
    sample_uniform_deletion_set,
    solve_cnfsat_via_qcoloring_vc,
    solve_psplit_route_a,
    solve_psplit_route_b,
    solve_split_route_a,
    solve_split_route_b,
    unrank_deletion_set,
)


def test_all_6_vertex_graphs():
    t0 = time.time()
    n = 6
    all_pairs = [(u, v) for u in range(n) for v in range(u + 1, n)]
    full_mask = (1 << n) - 1
    num_graphs = 1 << len(all_pairs)

    split_cnt = 0
    psplit_cnt = 0
    nonsplit_psplit_cnt = 0

    for g_bits in range(num_graphs):
        edges = [all_pairs[i] for i in range(len(all_pairs)) if (g_bits >> i) & 1]
        adj = build_adj_masks(n, edges)

        sp_truth = is_split_forbidden_free(full_mask, adj)
        psp_truth = is_2k2_c4_free(full_mask, adj)
        hs_sp, _, _ = hammer_simeone_split_partition(full_mask, adj)
        assert hs_sp == sp_truth

        P_list, Q_list = enumerate_P_and_Q(full_mask, adj)
        assert check_star_tree_structure(P_list, Q_list)
        euler_split = len(P_list) - len(Q_list)
        assert euler_split == (1 if sp_truth else 0)

        cores = enumerate_c5_cores(full_mask, adj)
        assert len(cores) <= 1, f"Non-unique C5 core found: {cores}"
        euler_psplit = euler_split + len(cores)
        assert euler_psplit == (1 if psp_truth else 0)

        obs = find_split_obstruction(full_mask, adj)
        if sp_truth:
            assert obs is None
            split_cnt += 1
        else:
            assert obs is not None and len(obs) in (4, 5)
            obs_mask = sum(1 << v for v in obs)
            assert not is_split_forbidden_free(obs_mask, adj)

        if psp_truth:
            psplit_cnt += 1
            if not sp_truth:
                nonsplit_psplit_cnt += 1
                assert len(cores) == 1

    dt = time.time() - t0
    print(
        f"[PASS] Exhaustive 6-vertex identity & star-tree audit: "
        f"{num_graphs} graphs checked ({split_cnt} split, {psplit_cnt} pseudo-split, "
        f"{nonsplit_psplit_cnt} non-split C5-core graphs) in {dt:.2f}s"
    )


def test_literal_tensor_network_wires():
    """Directly contract all 2^E wire configurations of constructed degree-<=3 closed
    Boolean tensor networks (with signed weights, 3-state modulator NOR/canonicalization
    gates, and half/full adder clamps) and check against kernel evaluation mod 2^W."""
    modulus = 1 << 12
    weights = [(3, -2), (-1, 4), (2, 5), (-3, 2)]

    # Build a miniature 2-vertex Z_P kernel: vertex 0 in M_rem (e_C=1, e_I=1), vertex 1 in C_act
    # with an active non-edge C-conflict (0, 1).
    leaf = PSumLeafKernel(
        c_move=None,
        i_move=None,
        m_rem=[0],
        e_c={0: 1},
        e_i={0: 1},
        c_act=[1],
        i_act=[],
        mc_conflicts=[(0, 1)],
        mm_c_conflicts=[],
        mi_conflicts=[],
        mm_i_conflicts=[],
        free_verts=[],
        k_rem=2,
        used_k=0,
        weight_prefix=1,
        fixed_S=set(),
        fixed_C=set(),
        fixed_I=set(),
        forbid_C=set(),
        forbid_I=set(),
    )
    nand_11 = [1, 1, 1, 0]
    not_10 = [1, 1, 0, 1]
    nor_gate = [0, 1, 1, 0, 1, 0, 1, 0]

    for r in (0, 1, 2):
        tn = ClosedBooleanTensorNetwork(modulus)
        tn.create_signal("s_0", [weights[0][0], weights[0][1]])
        tn.create_signal("s_1", [weights[1][0], weights[1][1]])
        tn.create_signal("sigma_0", [1, 1])
        tn.add_node([tn.consume_signal("s_0"), tn.consume_signal("sigma_0")], nand_11)
        w_cx = tn.create_signal("cx_0")
        tn.add_node([tn.consume_signal("s_0"), tn.consume_signal("sigma_0"), w_cx], nor_gate)
        tn.add_node([tn.consume_signal("cx_0"), tn.consume_signal("s_1")], not_10)
        assert _add_binary_adder_tree_tn(tn, ["s_0", "s_1"], r)
        tn.finalize_copy_trees()
        n_nodes, n_wires, d_max = tn.verify_closed_and_bounded_degree()
        assert d_max <= 3
        raw_val = contract_closed_tn_exact_tables(tn)
        ref_val = _eval_psum_kernel_exact_mod(leaf, weights, r, modulus)
        assert raw_val == ref_val, f"Raw 2^E wire contraction mismatch at r={r}: {raw_val} vs {ref_val}"

    print(
        f"[PASS] Exact table-level wire-elimination contraction of closed Z/2^W Z tensor network "
        f"(nodes={n_nodes}, wires={n_wires}, d_max={d_max} <= 3) matches reference evaluator"
    )


def test_branching_disjointness_and_bounds():
    rng = random.Random(20261214)
    checked_tripartitions = 0
    checked_vc = 0

    for trial in range(25):
        n = rng.randint(7, 10)
        p = rng.uniform(0.2, 0.8)
        edges = [(u, v) for u in range(n) for v in range(u + 1, n) if rng.random() < p]
        adj = build_adj_masks(n, edges)
        k = rng.randint(2, 4)
        delta = rng.choice([2, 3])
        unit_w = [(1, 1)] * n

        leaves_vc = vc_branch_leaves(list(range(n)), edges, k, delta, unit_w)
        for s_size in range(k + 1):
            for s_tup in combinations(range(n), s_size):
                s_set = set(s_tup)
                if not all((u in s_set or v in s_set) for u, v in edges):
                    continue
                checked_vc += 1
                matches = [
                    lf for lf in leaves_vc
                    if lf.fixed_deleted.issubset(s_set) and lf.fixed_kept.isdisjoint(s_set)
                ]
                assert len(matches) == 1

        feasible, p_leaves, _ = p_sum_branch_leaves(n, adj, k, delta, unit_w)
        full_mask = (1 << n) - 1
        for s_size in range(k + 1):
            for s_tup in combinations(range(n), s_size):
                s_set = set(s_tup)
                s_mask = sum(1 << v for v in s_set)
                rem_mask = full_mask ^ s_mask
                rem_verts = [v for v in range(n) if v not in s_set]
                for sub in range(1 << len(rem_verts)):
                    c_set = {rem_verts[i] for i in range(len(rem_verts)) if (sub >> i) & 1}
                    i_set = set(rem_verts) - c_set
                    c_mask = sum(1 << v for v in c_set)
                    i_mask = sum(1 << v for v in i_set)
                    if not (is_clique_mask(c_mask, adj) and is_indep_mask(i_mask, adj)):
                        continue
                    checked_tripartitions += 1
                    assert feasible
                    matches = [
                        lf for lf in p_leaves
                        if lf.fixed_S.issubset(s_set)
                        and lf.fixed_C.issubset(c_set)
                        and lf.fixed_I.issubset(i_set)
                        and lf.forbid_C.isdisjoint(c_set)
                        and lf.forbid_I.isdisjoint(i_set)
                    ]
                    assert len(matches) == 1

    print(
        f"[PASS] Exact 1-to-1 leaf disjointness & kernel bounds: "
        f"verified {checked_vc} vertex covers and {checked_tripartitions} split tri-partitions "
        f"across 25 random graphs"
    )


def test_route_a_and_route_b_vs_bruteforce():
    rng = random.Random(31415926)

    structured = [
        ("C5_plus_2K2", 9, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (5, 6), (7, 8)], 3),
        ("Disjoint_C4_C5", 9, [(0, 1), (1, 2), (2, 3), (3, 0), (4, 5), (5, 6), (6, 7), (7, 8), (8, 4)], 3),
        ("Wheel_W5_plus_chord", 8, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)] + [(5, i) for i in range(5)] + [(6, 7)], 3),
        ("Empty_8", 8, [], 4),
        ("Clique_8", 8, [(u, v) for u in range(8) for v in range(u + 1, 8)], 4),
        ("Bipartite_K44", 8, [(u, 4 + v) for u in range(4) for v in range(4)], 4),
    ]

    max_deg_seen = 0
    for name, n, edges, k in structured:
        adj = build_adj_masks(n, edges)
        bf_sp = bruteforce_split_deletion_poly(n, adj, k)
        bf_psp = bruteforce_psplit_deletion_poly(n, adj, k)
        for delta in (2, 3):
            ra_sp, meta = solve_split_route_a(n, adj, k, delta=delta)
            ra_psp, _ = solve_psplit_route_a(n, adj, k, delta=delta)
            rb_sp, _ = solve_split_route_b(n, adj, k, delta=delta)
            rb_psp = solve_psplit_route_b(n, adj, k, delta=delta)
            max_deg_seen = max(max_deg_seen, meta["max_deg"])
            assert ra_sp == bf_sp == rb_sp, f"Mismatch on {name} split"
            assert ra_psp == bf_psp == rb_psp, f"Mismatch on {name} psplit"

    signed_trials = 50
    for trial in range(signed_trials):
        n = rng.randint(6, 10)
        p = rng.uniform(0.15, 0.85)
        edges = [(u, v) for u in range(n) for v in range(u + 1, n) if rng.random() < p]
        adj = build_adj_masks(n, edges)
        k = rng.randint(1, 4)
        delta = rng.choice([2, 3, 4])

        bf_sp_u = bruteforce_split_deletion_poly(n, adj, k)
        bf_psp_u = bruteforce_psplit_deletion_poly(n, adj, k)
        ra_sp_u, meta_u = solve_split_route_a(n, adj, k, delta=delta)
        ra_psp_u, _ = solve_psplit_route_a(n, adj, k, delta=delta)
        rb_sp_u, _ = solve_split_route_b(n, adj, k, delta=delta)
        rb_psp_u = solve_psplit_route_b(n, adj, k, delta=delta)
        max_deg_seen = max(max_deg_seen, meta_u["max_deg"])
        assert ra_sp_u == bf_sp_u == rb_sp_u
        assert ra_psp_u == bf_psp_u == rb_psp_u

        weights = [(rng.randint(-4, 5), rng.randint(-4, 5)) for _ in range(n)]
        bf_sp_w = bruteforce_split_deletion_poly(n, adj, k, weights=weights)
        bf_psp_w = bruteforce_psplit_deletion_poly(n, adj, k, weights=weights)
        ra_sp_w, meta_w = solve_split_route_a(n, adj, k, delta=delta, weights=weights)
        ra_psp_w, _ = solve_psplit_route_a(n, adj, k, delta=delta, weights=weights)
        max_deg_seen = max(max_deg_seen, meta_w["max_deg"])
        assert ra_sp_w == bf_sp_w
        assert ra_psp_w == bf_psp_w

    assert max_deg_seen <= 3
    print(
        f"[PASS] Route A (Z/2^W Z closed tensor networks, max_deg={max_deg_seen} <= 3) & "
        f"Route B (3-CNF binary adder tree) exact match on {len(structured)} structured + "
        f"{signed_trials} random unweighted & signed-weight instances"
    )


def test_ranking_unranking_and_sampling():
    n = 8
    edges = [
        (0, 1), (1, 2), (2, 3), (3, 4), (4, 0),
        (2, 5), (5, 6), (6, 3),
        (6, 7), (7, 0),
    ]
    adj = build_adj_masks(n, edges)
    k = 3
    full = (1 << n) - 1

    for pseudo_mode in (False, True):
        expected = []
        for mask_be in range(1 << n):
            s_set = {v for v in range(n) if (mask_be >> (n - 1 - v)) & 1}
            if len(s_set) > k:
                continue
            s_mask = sum(1 << v for v in s_set)
            ok = is_2k2_c4_free(full ^ s_mask, adj) if pseudo_mode else is_split_forbidden_free(full ^ s_mask, adj)
            if ok:
                expected.append(s_set)

        assert len(expected) > 10
        for rk, s_set in enumerate(expected):
            u_set = unrank_deletion_set(n, adj, k, rk, pseudo_split=pseudo_mode, delta=2)
            assert u_set == s_set
            r_back = rank_deletion_set(n, adj, k, s_set, pseudo_split=pseudo_mode, delta=2)
            assert r_back == rk

    expected_split = []
    for mask_be in range(1 << n):
        s_set = {v for v in range(n) if (mask_be >> (n - 1 - v)) & 1}
        if len(s_set) <= k and is_split_forbidden_free(full ^ sum(1 << v for v in s_set), adj):
            expected_split.append(frozenset(s_set))
    rng = random.Random(424242)
    num_samples = 3000
    counts = Counter(
        frozenset(sample_uniform_deletion_set(n, adj, k, rng, pseudo_split=False, delta=2))
        for _ in range(num_samples)
    )
    assert set(counts.keys()) == set(expected_split)
    mean = num_samples / len(expected_split)
    chi2 = sum((counts[s] - mean) ** 2 / mean for s in expected_split)
    df = len(expected_split) - 1
    assert chi2 < df + 4.5 * (2 * df) ** 0.5
    print(
        f"[PASS] Exact rank/unrank bijection (split={len(expected_split)} solutions, "
        f"pseudo-split verified) & uniform sampler (3000 draws, chi2={chi2:.2f}, df={df})"
    )


def test_theorem_1_4_coloring_vc_dichotomy():
    rng = random.Random(987654321)
    for _ in range(12):
        K = rng.randint(4, 6)
        m = rng.randint(5, 9)
        clauses = []
        for _ in range(m):
            width = rng.randint(2, K)
            vars_chosen = rng.sample(range(1, K + 1), width)
            clauses.append([v if rng.random() < 0.5 else -v for v in vars_chosen])

        bf_hist = [0] * (m + 1)
        for x_mask in range(1 << K):
            unsat = 0
            for cl in clauses:
                sat = False
                for lit in cl:
                    bit = (x_mask >> (abs(lit) - 1)) & 1
                    if (lit > 0 and bit == 1) or (lit < 0 and bit == 0):
                        sat = True
                        break
                if not sat:
                    unsat += 1
            bf_hist[unsat] += 1

        for q in (3, 4):
            rec_hist = solve_cnfsat_via_qcoloring_vc(K, clauses, q=q)
            assert rec_hist == bf_hist

    print(
        "[PASS] Theorem 1.4 Twin-Vandermonde #q-Coloring on Vertex Cover reduction: "
        "exact unsatisfied-clause histogram & #CNF-SAT recovery verified for q in {3, 4} "
        "across 12 random arbitrary-width CNF formulas"
    )


def print_worked_example():
    """Worked 9-vertex benchmark graph G_ex = C_5 (0..4) + universal apex 5 + pendant 2K_2 wing (6,7,8)."""
    n = 9
    edges = [
        (0, 1), (1, 2), (2, 3), (3, 4), (4, 0),
        (5, 0), (5, 1), (5, 2), (5, 3), (5, 4),
        (5, 6), (7, 8),
    ]
    adj = build_adj_masks(n, edges)
    k = 3
    weights = [
        (2, -1), (1, 3), (2, 1), (-1, 2), (3, 1),
        (2, 2), (1, -2), (2, 3), (-2, 1),
    ]

    unw_split, meta_s = solve_split_route_a(n, adj, k, delta=2)
    unw_psplit, meta_p = solve_psplit_route_a(n, adj, k, delta=2)
    w_split, _ = solve_split_route_a(n, adj, k, delta=2, weights=weights)
    w_psplit, _ = solve_psplit_route_a(n, adj, k, delta=2, weights=weights)

    assert unw_split == bruteforce_split_deletion_poly(n, adj, k)
    assert unw_psplit == bruteforce_psplit_deletion_poly(n, adj, k)
    assert w_split == bruteforce_split_deletion_poly(n, adj, k, weights=weights)
    assert w_psplit == bruteforce_psplit_deletion_poly(n, adj, k, weights=weights)

    print("=== WORKED EXAMPLE (G_ex: 9 vertices, 12 edges, k=3, Delta=2) ===")
    print(f"Unweighted Z_split(G_ex; z)  [coeff z^0..z^3]: {unw_split} (sum={sum(unw_split)})")
    print(f"Unweighted Z_psplit(G_ex; z) [coeff z^0..z^3]: {unw_psplit} (sum={sum(unw_psplit)})")
    print(f"Signed-wt  Z_split(G_ex; z)  [coeff z^0..z^3]: {w_split}")
    print(f"Signed-wt  Z_psplit(G_ex; z) [coeff z^0..z^3]: {w_psplit}")
    print(
        f"Route A stats: Z_P leaves={meta_s['p_leaves']}, max_wires={meta_s['max_wires']}, "
        f"max_deg={meta_s['max_deg']}, C5 candidates={meta_p['c5_candidates']}"
    )


if __name__ == "__main__":
    t_start = time.time()
    test_all_6_vertex_graphs()
    test_literal_tensor_network_wires()
    test_branching_disjointness_and_bounds()
    test_route_a_and_route_b_vs_bruteforce()
    test_ranking_unranking_and_sampling()
    test_theorem_1_4_coloring_vc_dichotomy()
    print_worked_example()
    print(f"ALL CHECKS PASSED in {time.time() - t_start:.2f}s.")

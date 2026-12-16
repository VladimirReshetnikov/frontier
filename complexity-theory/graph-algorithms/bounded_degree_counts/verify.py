"""Exhaustive finite verification suite for bounded_degree_counts.

Verifies:
  1. Disjointness & exhaustiveness of truncated-neighborhood branching leaves
     across random graphs, cliques, stars, complete bipartite graphs, and
     non-uniform degree caps (r = 0, 1, 2, 3).
  2. Exact agreement of Route A (modular Z/2^W Z tensor contraction + Newton
     interpolation + free-vertex factoring) with brute-force enumeration for:
       - unweighted #k-Bounded-Degree-r Deletion (r = 0, 1, 2, 3),
       - arbitrary signed integer vertex weights,
       - arbitrary signed integer vertex + edge weights for r = 0 (#k-Vertex Cover),
       - Independent Vertex Covers (b_e(1, 1) = 0),
       - exact bivariate edge-coverage polynomial sum_{|S|<=k} x^{|S|} y^{|E(G[S])|}.
  3. Exact agreement of Route B (linear-size binary adder tree 3-CNF encoding)
     with brute-force enumeration for unweighted instances.
  4. Exact bijection of lexicographic rank_solution / unrank_solution and
     uniform sampling.
  5. Analytical kernel bounds (|H|, |U_act|, |E_act|, E_TN, leaf count vs
     analytical recurrence bound).
  6. Generates a detailed worked example transcript for Section 9 of the paper.
"""

from __future__ import annotations

import math
import random
from typing import Dict, List, Sequence, Tuple

from branching import LeafInstance, brute_force_counts, generate_leaves, normalize_graph
from cnf_encoder import encode_leaf_to_3cnf, solve_unweighted_via_3cnf
from sampling import rank_solution, sample_uniform, unrank_solution
from tensor_model import analyze_leaf_tensor_network, solve_via_leaves


def random_graph(n: int, p: float, rng: random.Random) -> List[Tuple[int, int]]:
    edges = []
    for u in range(n):
        for v in range(u + 1, n):
            if rng.random() < p:
                edges.append((u, v))
    return edges


def check_leaf_partition_disjointness(
    n: int,
    edges: Sequence[Tuple[int, int]],
    caps: Sequence[int],
    k: int,
    leaves: Sequence[LeafInstance],
) -> int:
    """Verify every valid deletion set of size <= k falls in EXACTLY ONE leaf."""
    adj = normalize_graph(n, edges)
    valid_masks: List[int] = []
    for mask in range(1 << n):
        if mask.bit_count() > k:
            continue
        ok = True
        for v in range(n):
            if (mask >> v) & 1:
                continue
            deg_kept = sum(1 for u in adj[v] if not ((mask >> u) & 1))
            if deg_kept > caps[v]:
                ok = False
                break
        if ok:
            valid_masks.append(mask)

    for mask in valid_masks:
        hits = 0
        for leaf in leaves:
            if all((mask >> v) & 1 for v in leaf.forced_deleted) and all(
                not ((mask >> v) & 1) for v in leaf.forced_kept
            ):
                hits += 1
        assert hits == 1, f"Mask {bin(mask)} matched {hits} leaves (expected 1)."
    return len(valid_masks)


def check_kernel_bounds(
    leaves: Sequence[LeafInstance], k: int, delta: int, r_max: int
) -> Dict[str, int]:
    """Verify analytical kernel and tensor-network bounds on every leaf."""
    max_h = 0
    max_u = 0
    max_e_tn = 0
    max_deg_tn = 0
    for leaf in leaves:
        kr = leaf.k_rem
        assert len(leaf.overloaded) <= kr * (delta + r_max), (
            f"|H|={len(leaf.overloaded)} > k_rem*(delta+r)={kr * (delta + r_max)}"
        )
        incidences = sum(len(leaf.adj_und[v]) for v in leaf.overloaded)
        assert incidences <= (r_max + 2) * kr * (delta + r_max), (
            f"{incidences} incidences exceeded linear bound"
        )
        assert len(leaf.active_vertices) <= (r_max + 3) * kr * (delta + r_max), (
            f"|U_act|={len(leaf.active_vertices)} exceeded linear bound"
        )
        if r_max == 0:
            assert len(leaf.active_vertices) <= kr * delta, (
                f"r=0: |U_act|={len(leaf.active_vertices)} > k_rem*delta={kr * delta}"
            )
        stats = analyze_leaf_tensor_network(leaf, r_max)
        if r_max == 0:
            assert stats.num_active_edges <= kr * (delta - 1), (
                f"r=0: |E_act|={stats.num_active_edges} > k_rem*(delta-1)"
            )
            assert stats.max_node_boolean_degree <= 3
        else:
            b_r = max(1, math.ceil(math.log2(r_max + 2)))
            assert stats.max_node_boolean_degree <= max(3, 3 * b_r)
        max_h = max(max_h, len(leaf.overloaded))
        max_u = max(max_u, len(leaf.active_vertices))
        max_e_tn = max(max_e_tn, stats.total_boolean_edges)
        max_deg_tn = max(max_deg_tn, stats.max_node_boolean_degree)

    b_dr = sum(math.comb(delta + r_max, j) for j in range(r_max + 1))
    rec = [1] * (k + 1)
    for j in range(1, k + 1):
        rec[j] = rec[j - 1] + (b_dr * rec[j - delta] if j >= delta else 0)
    assert len(leaves) <= rec[k], f"Leaves {len(leaves)} > recurrence bound {rec[k]}"
    return {
        "leaves": len(leaves),
        "rec_bound": rec[k],
        "max_H": max_h,
        "max_U_act": max_u,
        "max_E_TN": max_e_tn,
        "max_deg_TN": max_deg_tn,
    }


def run_all_checks() -> None:
    rng = random.Random(20261214)
    print("=== BOUNDED-DEGREE EXACT COUNTING VERIFICATION SUITE ===")

    # 1. Structured graphs + random graphs: disjointness, Route A (unweighted & signed), kernel bounds.
    structured_cases: List[Tuple[str, int, List[Tuple[int, int]], List[int], int, int]] = [
        ("K_8 (r=0, k=7, d=3)", 8, [(i, j) for i in range(8) for j in range(i + 1, 8)], [0] * 8, 7, 3),
        ("K_9 (r=2, k=6, d=3)", 9, [(i, j) for i in range(9) for j in range(i + 1, 9)], [2] * 9, 6, 3),
        ("Star K_{1,9} (r=1, k=5, d=3)", 10, [(0, i) for i in range(1, 10)], [1] * 10, 5, 3),
        ("K_{4,5} (r=1, k=4, d=2)", 9, [(i, 4 + j) for i in range(4) for j in range(5)], [1] * 9, 4, 2),
        (
            "Non-uniform caps on K_{3,6}",
            9,
            [(i, 3 + j) for i in range(3) for j in range(6)],
            [0, 1, 2, 0, 1, 2, 1, 0, 2],
            5,
            3,
        ),
    ]

    print("\n[1] Structured Graphs (Disjointness + Signed Vertex Weights + Kernel Bounds)")
    for name, n, edges, caps, k, delta in structured_cases:
        weights = [(rng.randint(-4, 5), rng.randint(-4, 5)) for _ in range(n)]
        bf = brute_force_counts(n, edges, caps, k, weights=weights)
        leaves_unw = generate_leaves(n, edges, caps, k, delta=delta)
        n_valid = check_leaf_partition_disjointness(n, edges, caps, k, leaves_unw)
        kstats = check_kernel_bounds(leaves_unw, k, delta, max(caps))

        leaves_w = generate_leaves(n, edges, caps, k, delta=delta, weights=weights)
        got = solve_via_leaves(leaves_w, k)
        assert got == bf, f"Mismatch on {name}: got {got} != bf {bf}"
        print(
            f"  PASS {name:30s} | valid={n_valid:4d} | leaves={kstats['leaves']:3d} "
            f"(<= {kstats['rec_bound']:5d}) | max|U_act|={kstats['max_U_act']:2d} | max E_TN={kstats['max_E_TN']:3d}"
        )

    # 2. Random stress suite across r in {0, 1, 2, 3} and non-uniform caps.
    print("\n[2] Random Stress Suite (60 instances across r=0,1,2,3 & non-uniform caps)")
    total_random = 0
    for r_mode in [0, 1, 2, 3, -1]:  # -1 = non-uniform caps in {0,1,2,3}
        for trial in range(12):
            n = rng.randint(8, 11)
            p = rng.uniform(0.25, 0.75)
            edges = random_graph(n, p, rng)
            if r_mode == -1:
                caps = [rng.randint(0, 3) for _ in range(n)]
            else:
                caps = [r_mode] * n
            k = rng.randint(2, min(6, n - 1))
            delta = rng.choice([2, 3, 4])
            weights = [(rng.randint(-3, 4), rng.randint(-3, 4)) for _ in range(n)]

            leaves_unw = generate_leaves(n, edges, caps, k, delta=delta)
            check_leaf_partition_disjointness(n, edges, caps, k, leaves_unw)
            check_kernel_bounds(leaves_unw, k, delta, max(caps))

            bf = brute_force_counts(n, edges, caps, k, weights=weights)
            leaves_w = generate_leaves(n, edges, caps, k, delta=delta, weights=weights)
            got = solve_via_leaves(leaves_w, k)
            assert got == bf, f"Random mismatch r_mode={r_mode} trial={trial}: {got} != {bf}"
            total_random += 1
    print(f"  PASS all {total_random} random instances (disjointness, bounds, exact signed counts).")

    # 3. Signed Edge-Weighted #k-Vertex Cover (r = 0), Independent VC, and Bivariate Polynomial.
    print("\n[3] Signed Edge-Weighted #k-Vertex Cover (r=0), Independent VC, & Bivariate Coverage")
    for trial in range(15):
        n = rng.randint(8, 10)
        edges = random_graph(n, rng.uniform(0.3, 0.7), rng)
        caps = [0] * n
        k = rng.randint(3, 6)
        delta = rng.choice([2, 3])
        weights = [(rng.randint(-3, 3), rng.randint(-3, 3)) for _ in range(n)]
        edge_weights = {
            (min(u, v), max(u, v)): (
                0,
                rng.randint(-2, 3),
                rng.randint(-2, 3),
                rng.randint(-2, 3),
            )
            for u, v in edges
        }
        bf = brute_force_counts(n, edges, caps, k, weights=weights, edge_weights=edge_weights)
        leaves = generate_leaves(n, edges, caps, k, delta=delta, weights=weights, edge_weights=edge_weights)
        got = solve_via_leaves(leaves, k, edge_weights=edge_weights)
        assert got == bf, f"Edge-weighted VC mismatch trial {trial}: {got} != {bf}"

    # Independent Vertex Covers on a bipartite graph (two components + isolated vertex) so counts are rich.
    n_ivc = 10
    edges_ivc = [(0, 4), (0, 5), (1, 4), (1, 5), (1, 6), (2, 7), (2, 8), (3, 7), (3, 8)]
    ew_ivc = {(min(u, v), max(u, v)): (0, 1, 1, 0) for u, v in edges_ivc}
    bf_ivc = brute_force_counts(n_ivc, edges_ivc, [0] * n_ivc, 6, edge_weights=ew_ivc)
    leaves_ivc = generate_leaves(n_ivc, edges_ivc, [0] * n_ivc, 6, delta=2, edge_weights=ew_ivc)
    got_ivc = solve_via_leaves(leaves_ivc, 6, edge_weights=ew_ivc)
    assert got_ivc == bf_ivc and sum(got_ivc) > 0

    # Bivariate edge-coverage polynomial P(x, y) = sum_{|S|<=k} x^{|S|} y^{|E(G[S])|} at y = 3.
    y_val = 3
    ew_biv = {(min(u, v), max(u, v)): (0, 1, 1, y_val) for u, v in edges_ivc}
    bf_biv = brute_force_counts(n_ivc, edges_ivc, [0] * n_ivc, 6, edge_weights=ew_biv)
    leaves_biv = generate_leaves(n_ivc, edges_ivc, [0] * n_ivc, 6, delta=2, edge_weights=ew_biv)
    got_biv = solve_via_leaves(leaves_biv, 6, edge_weights=ew_biv)
    assert got_biv == bf_biv and sum(got_biv) > 0
    print("  PASS 15 random signed edge-weighted #k-VC instances.")
    print(f"  PASS Independent Vertex Cover counts (n=10 bipartite): {got_ivc}")
    print(f"  PASS Bivariate edge-coverage P(x, y=3): {got_biv}")

    # 4. Route B: Exact 3-CNF Tseitin encoding with linear-size binary adder tree.
    print("\n[4] Route B (#3-SAT Tseitin + Linear Binary Adder Tree Verification)")
    cnf_tests = 0
    max_vars_seen = 0
    max_clauses_seen = 0
    for r_val in [0, 1, 2]:
        for trial in range(5):
            n = 8
            edges = random_graph(n, 0.45, rng)
            caps = [r_val] * n if trial < 4 else [rng.randint(0, r_val) for _ in range(n)]
            k = 4
            delta = 2
            bf = brute_force_counts(n, edges, caps, k)
            leaves = generate_leaves(n, edges, caps, k, delta=delta)
            got_3cnf = solve_unweighted_via_3cnf(leaves, k)
            assert got_3cnf == bf, f"Route B mismatch r={r_val} trial={trial}: {got_3cnf} != {bf}"
            for leaf in leaves:
                if leaf.active_vertices:
                    cnf = encode_leaf_to_3cnf(leaf, min(leaf.k_rem, len(leaf.active_vertices)))
                    assert all(1 <= len(cl) <= 3 for cl in cnf.clauses)
                    max_vars_seen = max(max_vars_seen, cnf.num_vars)
                    max_clauses_seen = max(max_clauses_seen, len(cnf.clauses))
            cnf_tests += 1
    print(
        f"  PASS all {cnf_tests} Route B #3-SAT instances (all clauses width <= 3; "
        f"max vars={max_vars_seen}, max clauses={max_clauses_seen})."
    )

    # 5. Exact Ranking, Unranking, and Uniform Sampling.
    print("\n[5] Exact Ranking, Unranking, and Uniform Sampling")
    n_s = 9
    edges_s = [(0, 1), (0, 2), (0, 3), (1, 2), (2, 3), (3, 4), (4, 5), (4, 6), (5, 6), (6, 7), (7, 8), (5, 8)]
    caps_s = [1] * n_s
    k_s = 4
    bf_s = brute_force_counts(n_s, edges_s, caps_s, k_s)
    total_sols = bf_s[k_s]
    assert total_sols > 0, f"Expected non-zero solutions for k={k_s}, got {bf_s}"
    unranked_list = [unrank_solution(n_s, edges_s, caps_s, k_s, delta=2, rank_idx=i) for i in range(total_sols)]
    assert len(set(unranked_list)) == total_sols
    bitstrings = [tuple(1 if v in sol else 0 for v in range(n_s)) for sol in unranked_list]
    assert bitstrings == sorted(bitstrings)
    for i, sol in enumerate(unranked_list):
        assert rank_solution(n_s, edges_s, caps_s, k_s, delta=2, sol=sol) == i
    sample_draw = sample_uniform(n_s, edges_s, caps_s, k_s, delta=2, rng=rng)
    assert sample_draw in set(unranked_list)
    print(
        f"  PASS exact rank/unrank bijection on all {total_sols} size-{k_s} solutions "
        f"(first={unranked_list[0]}, last={unranked_list[-1]}, sample={sample_draw})."
    )

    # 6. Worked Example Transcript for Section 9 of the paper.
    print("\n[6] Worked Example Transcript (for Paper Section 9)")
    w_n = 10
    w_edges = [
        (0, 1), (0, 2), (0, 3), (0, 4), (0, 5),
        (1, 2), (3, 4), (5, 6), (6, 7), (7, 8), (6, 8), (8, 9),
    ]
    w_caps = [1] * w_n
    w_k = 5
    w_delta = 3
    w_leaves = generate_leaves(w_n, w_edges, w_caps, w_k, delta=w_delta)
    w_bf = brute_force_counts(w_n, w_edges, w_caps, w_k)
    w_route_a = solve_via_leaves(w_leaves, w_k)
    w_route_b = solve_unweighted_via_3cnf(w_leaves, w_k)
    assert w_bf == w_route_a == w_route_b
    print(f"  Graph: n={w_n}, |E|={len(w_edges)}, uniform r=1, k={w_k}, Delta={w_delta}")
    print(f"  Exact counts F_0..F_{w_k} = {w_bf} (Route A == Route B == Brute Force)")
    print(f"  Generated {len(w_leaves)} disjoint leaves:")
    for idx, lf in enumerate(w_leaves, 1):
        st = analyze_leaf_tensor_network(lf, 1)
        poly_lf = solve_via_leaves([lf], w_k)
        print(
            f"    Leaf {idx}: forced_del={list(lf.forced_deleted)}, forced_kept={list(lf.forced_kept)}, "
            f"k_rem={lf.k_rem}, |H|={len(lf.overloaded)}, |U_act|={len(lf.active_vertices)}, "
            f"|V_free|={len(lf.free_vertices)}, E_TN={st.total_boolean_edges}, contrib={poly_lf}"
        )
    print("\nALL CHECKS PASSED SUCCESSFULLY.")


if __name__ == "__main__":
    run_all_checks()

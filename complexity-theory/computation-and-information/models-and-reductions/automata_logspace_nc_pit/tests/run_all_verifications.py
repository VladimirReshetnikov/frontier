"""
Master verification suite for:
  "Binary-Alphabet Two-Way Succinctness, Probabilistic Coin-Clock Automata,
   and Logspace Spectral and Noncommutative Identity Testing"
"""

from __future__ import annotations
from fractions import Fraction
from itertools import product
import json
from pathlib import Path
import sys
from typing import Dict, FrozenSet, List, Set, Tuple
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from src.two_way_automata import (
    LEFT_END,
    OwlCoinClock2PFA,
    RIGHT_END,
    TwoWayNFA,
    build_binary_1nfa_for_owl,
    build_binary_2nfa_for_owl,
    contract_binary_automaton_to_owl,
    encode_relation_flat,
    encode_relation_row_delimited,
    is_in_owl,
)
from src.logspace_laplacian_roabp import (
    deterministic_roabp_equivalence_and_witness,
    solve_eulerian_laplacian_greens,
)
from src.nc_modular_pit import (
    NCFormulaNode,
    apply_word_rational_column,
    build_modular_hitting_tuple,
    build_rational_hitting_tuple,
    next_primes_above,
    standard_polynomial_amitsur_levitzki,
    universal_clearing_denominator,
)


def random_relation(rng: np.random.Generator, h: int, density: float = 0.35) -> FrozenSet[Tuple[int, int]]:
    pairs = set()
    for i in range(h):
        for j in range(h):
            if rng.random() < density:
                pairs.add((i, j))
    return frozenset(pairs)


def build_minimal_1dfa_for_binary_language(
    h: int, use_row_delimited: bool = True
) -> TwoWayNFA:
    """
    Builds an exact 1DFA (subset construction) from the binary 1NFA/2NFA for h=2
    to test the Block-Boundary Automaton Contraction Compiler (Lemma 3.2) on an
    actual deterministic binary acceptor and its complement!
    """
    assert h == 2
    enc_fn = encode_relation_row_delimited if use_row_delimited else encode_relation_flat
    all_rels = [
        frozenset((i, j) for idx, (i, j) in enumerate([(0, 0), (0, 1), (1, 0), (1, 1)]) if (mask >> idx) & 1)
        for mask in range(16)
    ]
    code_to_rel = {enc_fn(h, R): R for R in all_rels}
    L_B = len(next(iter(code_to_rel)))

    # Build trie over block codes of length L_B for EVERY subset S subseteq {0, 1} (4 subsets!)
    states: Set[str] = {"q_start", "q_acc", "q_dead"}
    trans: Dict[Tuple[str, str], List[Tuple[str, int]]] = {}

    def set_name(S: FrozenSet[int]) -> str:
        return "S_" + "".join(str(x) for x in sorted(S))

    all_subsets = [
        frozenset(),
        frozenset({0}),
        frozenset({1}),
        frozenset({0, 1}),
    ]
    trans[("q_start", LEFT_END)] = [(set_name(frozenset({0, 1})), +1)]
    trans[("q_dead", "0")] = [("q_dead", +1)]
    trans[("q_dead", "1")] = [("q_dead", +1)]
    trans[("q_dead", RIGHT_END)] = [("q_dead", 0)]

    valid_prefixes: Set[str] = set()
    for code in code_to_rel:
        for k in range(1, L_B):
            valid_prefixes.add(code[:k])

    for S in all_subsets:
        sn = set_name(S)
        states.add(sn)
        if S:
            trans[(sn, RIGHT_END)] = [("q_acc", 0)]
        else:
            trans[(sn, RIGHT_END)] = [("q_dead", 0)]

        for b in ("0", "1"):
            if b in valid_prefixes:
                p_st = f"{sn}_p_{b}"
                states.add(p_st)
                trans[(sn, b)] = [(p_st, +1)]
            else:
                trans[(sn, b)] = [("q_dead", +1)]

        for pref in sorted(valid_prefixes, key=len):
            p_st = f"{sn}_p_{pref}"
            states.add(p_st)
            trans[(p_st, RIGHT_END)] = [("q_dead", 0)]
            for b in ("0", "1"):
                cand = pref + b
                if len(cand) == L_B:
                    if cand in code_to_rel:
                        R = code_to_rel[cand]
                        nxt_S = frozenset(q for p in S for (a, q) in R if a == p)
                        trans[(p_st, b)] = [(set_name(nxt_S), +1)]
                    else:
                        trans[(p_st, b)] = [("q_dead", +1)]
                elif cand in valid_prefixes:
                    np_st = f"{sn}_p_{cand}"
                    states.add(np_st)
                    trans[(p_st, b)] = [(np_st, +1)]
                else:
                    trans[(p_st, b)] = [("q_dead", +1)]

    return TwoWayNFA(states, "q_start", {"q_acc"}, trans)


def verify_theorem_1_1_binary_sakoda_sipser() -> Dict[str, object]:
    rng = np.random.default_rng(2026121401)
    state_records = []

    for h in (2, 3, 4):
        m2 = build_binary_2nfa_for_owl(h)
        m1 = build_binary_1nfa_for_owl(h)
        well_formed_checked = 0
        malformed_checked = 0

        # 1. Exhaustive empty + 1-letter + sampled multi-letter YES/NO relation words
        words_to_test: List[List[FrozenSet[Tuple[int, int]]]] = [[]]
        if h == 2:
            all_r2 = [
                frozenset((i, j) for idx, (i, j) in enumerate([(0, 0), (0, 1), (1, 0), (1, 1)]) if (mask >> idx) & 1)
                for mask in range(16)
            ]
            for R in all_r2:
                words_to_test.append([R])
            for _ in range(80):
                l_w = int(rng.integers(2, 6))
                words_to_test.append([all_r2[int(rng.integers(0, 16))] for _ in range(l_w)])
        else:
            for _ in range(80):
                l_w = int(rng.integers(1, 5))
                words_to_test.append([random_relation(rng, h, 0.3) for _ in range(l_w)])

        for w in words_to_test:
            truth = is_in_owl(h, w)
            b_row = "".join(encode_relation_row_delimited(h, R) for R in w)
            b_flat = "".join(encode_relation_flat(h, R) for R in w)
            assert m2.accepts(list(b_row)) == truth, f"2NFA mismatch for h={h}"
            assert m1.accepts(list(b_flat)) == truth, f"1NFA mismatch for h={h}"
            well_formed_checked += 1

        # 2. Adversarial malformed binary strings (truncated, extra bits, flipped delimiters, random bitstrings)
        sample_R = frozenset({(0, h - 1), (h - 1, 0)})
        good_row = encode_relation_row_delimited(h, sample_R)
        good_flat = encode_relation_flat(h, sample_R)
        malformed_row = [
            "0", "1", "11", "10", good_row[:-1], good_row + "0", good_row + "11",
            "01" + good_row[2:], good_row[:2] + "10" + good_row[4:],
        ]
        malformed_flat = [
            "0", "1", "10", "11", good_flat[:-1], good_flat + "0", good_flat + "10",
            "00" + good_flat[2:], good_flat[:2] + "10" + good_flat[4:],
        ]
        for _ in range(40):
            r_len = int(rng.integers(1, len(good_row) + 5))
            s_rand = "".join("1" if rng.random() < 0.5 else "0" for _ in range(r_len))
            if r_len % len(good_row) != 0:
                malformed_row.append(s_rand)
            if r_len % len(good_flat) != 0:
                malformed_flat.append(s_rand)

        for bad in malformed_row:
            assert not m2.accepts(list(bad)), f"2NFA accepted malformed string on h={h}: {bad}"
            malformed_checked += 1
        for bad in malformed_flat:
            assert not m1.accepts(list(bad)), f"1NFA accepted malformed string on h={h}: {bad}"
            malformed_checked += 1

        state_records.append({
            "h": h,
            "binary_2nfa_states": m2.num_states(),
            "binary_1nfa_states": m1.num_states(),
            "well_formed_words_verified": well_formed_checked,
            "malformed_strings_rejected": malformed_checked,
        })

    # 3. Verify Block-Boundary Automaton Contraction Compiler (Lemma 3.2) on h=2:
    #    Both deterministic (2DFA -> 2DFA) and complementing (co-2NFA -> co-2NFA)!
    bin_dfa = build_minimal_1dfa_for_binary_language(2, use_row_delimited=True)
    assert bin_dfa.is_deterministic()
    all_r2_named = [
        (f"R_{mask}", frozenset((i, j) for idx, (i, j) in enumerate([(0, 0), (0, 1), (1, 0), (1, 1)]) if (mask >> idx) & 1))
        for mask in range(16)
    ]
    contracted_dfa = contract_binary_automaton_to_owl(2, bin_dfa, all_r2_named, use_row_delimited=True)
    assert contracted_dfa.is_deterministic()
    assert contracted_dfa.num_states() == 2 * bin_dfa.num_states() + 2

    # Complement automaton over {0, 1}: swap accept states on total 1DFA (q_dead vs S_nonempty)
    comp_acc = {st for st in bin_dfa.states if st == "q_dead"}  # Wait: on '>', non-accepting S_ enter q_dead!
    bin_comp = TwoWayNFA(bin_dfa.states, bin_dfa.initial_state, comp_acc, bin_dfa.transitions)
    contracted_comp = contract_binary_automaton_to_owl(2, bin_comp, all_r2_named, use_row_delimited=True)
    assert contracted_comp.num_states() == 2 * bin_comp.num_states() + 2

    contraction_words_checked = 0
    for l_w in (0, 1, 2):
        for tup in product(range(16), repeat=l_w):
            syms = [all_r2_named[idx][0] for idx in tup]
            rels = [all_r2_named[idx][1] for idx in tup]
            truth = is_in_owl(2, rels)
            assert contracted_dfa.accepts(syms) == truth
            assert contracted_comp.accepts(syms) == (not truth)
            contraction_words_checked += 1

    return {
        "binary_encodings": state_records,
        "contraction_compiler": {
            "source_binary_states": bin_dfa.num_states(),
            "contracted_owl_states": contracted_dfa.num_states(),
            "exhaustive_relation_words_verified": contraction_words_checked,
        },
    }


def verify_theorem_1_2_coin_clock_2pfa() -> Dict[str, object]:
    rng = np.random.default_rng(2026121402)
    records = []
    for h in (2, 3, 4):
        pfa = OwlCoinClock2PFA(h)
        min_yes_prob = Fraction(1, 1)
        max_no_prob = Fraction(0, 1)
        yes_cnt = 0
        no_cnt = 0

        # Adversarial "comb-trap" YES instance: at every step, h-1 dead-end branches exist,
        # and ONLY ONE unique surviving spine 0 -> 1 -> ... -> 0 reaches the end!
        comb_yes = []
        length_comb = 4
        for t in range(length_comb):
            u_spine = t % h
            v_spine = (t + 1) % h
            edges = {(u_spine, v_spine)}
            # Add dead-end lures from u_spine to other vertices that die at step t+1
            if t < length_comb - 1:
                for lure in range(h):
                    if lure != v_spine:
                        edges.add((u_spine, lure))
            comb_yes.append(frozenset(edges))
        assert is_in_owl(h, comb_yes)
        p_comb_yes = pfa.exact_acceptance_probability(comb_yes)
        assert p_comb_yes > Fraction(4, 5), f"Comb YES failed: {float(p_comb_yes)}"
        min_yes_prob = min(min_yes_prob, p_comb_yes)
        yes_cnt += 1

        # Adversarial "last-step break" NO instance: reaches step l-1 on all paths, dies at step l!
        comb_no = list(comb_yes[:-1]) + [frozenset()]
        assert not is_in_owl(h, comb_no)
        p_comb_no = pfa.exact_acceptance_probability(comb_no)
        assert p_comb_no == 0, f"Comb NO nonzero: {p_comb_no}"
        max_no_prob = max(max_no_prob, p_comb_no)
        no_cnt += 1

        # Random multi-step words
        for _ in range(18):
            lw = int(rng.integers(1, 5))
            w = [random_relation(rng, h, 0.28) for _ in range(lw)]
            pr = pfa.exact_acceptance_probability(w)
            if is_in_owl(h, w):
                assert pr > Fraction(4, 5), f"YES prob {float(pr)} <= 4/5"
                min_yes_prob = min(min_yes_prob, pr)
                yes_cnt += 1
            else:
                assert pr == 0, f"NO prob {pr} != 0"
                max_no_prob = max(max_no_prob, pr)
                no_cnt += 1

        records.append({
            "h": h,
            "states": len(pfa.state_names),
            "yes_instances": yes_cnt,
            "no_instances": no_cnt,
            "min_yes_acceptance_prob": round(float(min_yes_prob), 6),
            "max_no_acceptance_prob": float(max_no_prob),
        })
    return {"coin_clock_2pfa": records}


def verify_theorem_1_3_laplacian_and_roabp() -> Dict[str, object]:
    rng = np.random.default_rng(2026121403)

    # 1. Undirected weighted graphs (10 instances, n=8)
    max_undir_err = 0.0
    for _ in range(10):
        n = 8
        A = np.zeros((n, n))
        for i in range(n):
            j = (i + 1) % n
            w = float(rng.integers(1, 6))
            A[i, j] += w; A[j, i] += w
        for _ in range(8):
            u, v = rng.choice(n, size=2, replace=False)
            w = float(rng.integers(1, 5))
            A[u, v] += w; A[v, u] += w
        b = rng.integers(-5, 6, size=n).astype(float)
        b -= np.mean(b)
        if np.linalg.norm(b) < 1e-9:
            b[0] += 1.0; b[1] -= 1.0
        out = solve_eulerian_laplacian_greens(A, b, horizon_T=350)
        assert out["is_symmetric"] and out["rel_l2_error"] < 1e-8
        max_undir_err = max(max_undir_err, out["rel_l2_error"])

    # 2. Asymmetric strongly connected Eulerian directed graphs (10 instances, n=7, A != A^T)
    max_eul_err = 0.0
    for _ in range(10):
        n = 7
        A = np.zeros((n, n))
        # Directed Hamiltonian cycle of weight 2 + reverse cycle of weight 1 (strictly asymmetric!)
        for i in range(n):
            A[i, (i + 1) % n] += 2.0
            A[(i + 1) % n, i] += 1.0
        # Add random directed 3-cycles to keep D_in == D_out while breaking symmetry further
        for _ in range(6):
            u, v, w_node = rng.choice(n, size=3, replace=False)
            wt = float(rng.integers(1, 4))
            A[u, v] += wt
            A[v, w_node] += wt
            A[w_node, u] += wt
        assert not np.allclose(A, A.T)
        b = rng.integers(-5, 6, size=n).astype(float)
        b -= np.mean(b)
        if np.linalg.norm(b) < 1e-9:
            b[0] += 1.0; b[1] -= 1.0
        out = solve_eulerian_laplacian_greens(A, b, horizon_T=350)
        assert (not out["is_symmetric"]) and out["rel_l2_error"] < 1e-8
        max_eul_err = max(max_eul_err, out["rel_l2_error"])

    # 3. Width-w ROABP deterministic equivalence & witness extraction (20 trials: 10 equal, 10 unequal)
    p_mod = 101
    eq_ok = 0
    neq_ok = 0
    for trial in range(20):
        L = 5
        w = 3
        layers1 = [
            [[[int(rng.integers(-4, 5)) for _ in range(3)] for _ in range(w)] for _ in range(w)]
            for _ in range(L)
        ]
        u1 = [1, 0, 2]
        v1 = [1, -1, 1]

        # Apply invertible basis change P_t in GL_3(F_p) between layers so layers2 looks completely
        # different entrywise yet computes the EXACT same polynomial!
        P_list = [
            [[1, 2, 0], [0, 1, 3], [0, 0, 1]],
            [[1, 0, 4], [2, 1, 0], [0, 0, 1]],
            [[1, 1, 1], [0, 1, 2], [0, 0, 1]],
            [[2, 1, 0], [1, 1, 0], [0, 0, 1]],
        ]

        def inv_mod_3x3(M: List[List[int]]) -> List[List[int]]:
            arr = np.array(M, dtype=int)
            det = int(round(np.linalg.det(arr))) % p_mod
            inv_det = pow(det, p_mod - 2, p_mod)
            cof = np.zeros((3, 3), dtype=int)
            for r in range(3):
                for c in range(3):
                    minor = np.delete(np.delete(arr, r, axis=0), c, axis=1)
                    md = int(round(np.linalg.det(minor)))
                    sgn = -1 if ((r + c) & 1) else 1
                    cof[c, r] = (sgn * md * inv_det) % p_mod
            return cof.tolist()

        def poly_mat_mul_left(S: List[List[int]], MP: List[List[List[int]]]) -> List[List[List[int]]]:
            out_m = [[[0] * 3 for _ in range(w)] for _ in range(w)]
            for r in range(w):
                for c in range(w):
                    for k in range(w):
                        for d_i, cf in enumerate(MP[k][c]):
                            out_m[r][c][d_i] = (out_m[r][c][d_i] + S[r][k] * cf) % p_mod
            return out_m

        def poly_mat_mul_right(MP: List[List[List[int]]], S: List[List[int]]) -> List[List[List[int]]]:
            out_m = [[[0] * 3 for _ in range(w)] for _ in range(w)]
            for r in range(w):
                for c in range(w):
                    for k in range(w):
                        for d_i, cf in enumerate(MP[r][k]):
                            out_m[r][c][d_i] = (out_m[r][c][d_i] + cf * S[k][c]) % p_mod
            return out_m

        layers2 = [row for row in layers1]
        for t in range(L - 1):
            P_t = P_list[t]
            P_inv = inv_mod_3x3(P_t)
            layers2[t] = poly_mat_mul_right(layers2[t], P_t)
            layers2[t + 1] = poly_mat_mul_left(P_inv, layers2[t + 1])

        if trial >= 10:
            # Perturb a single high-degree term on the last layer so B_1 != B_2
            layers2[L - 1][0][0][2] = (layers2[L - 1][0][0][2] + 1) % p_mod

        is_eq, wit = deterministic_roabp_equivalence_and_witness(
            layers1, u1, v1, layers2, u1, v1, p_mod
        )
        if trial < 10:
            assert is_eq and wit is None
            eq_ok += 1
        else:
            assert (not is_eq) and (wit is not None)
            neq_ok += 1

    return {
        "undirected_laplacian_trials": 10,
        "max_undirected_rel_l2_error": max_undir_err,
        "asymmetric_eulerian_laplacian_trials": 10,
        "max_eulerian_rel_l2_error": max_eul_err,
        "roabp_equivalent_certified": eq_ok,
        "roabp_witnesses_extracted": neq_ok,
    }


def verify_theorem_1_4_nc_modular_pit() -> Dict[str, object]:
    # 1. Exact Telescoping Factorial-LCM Denominator Law across all words of length <= 4
    n_vars = 3
    d_dim = 8
    Lambda = universal_clearing_denominator(n_vars, d_dim)
    T_rat = build_rational_hitting_tuple(n_vars, d_dim)

    words_checked = 0
    max_raw_denom_bits = 0
    for length in range(1, 5):
        for w in product(range(n_vars), repeat=length):
            col = apply_word_rational_column(T_rat, w)
            for entry in col:
                max_raw_denom_bits = max(max_raw_denom_bits, entry.denominator.bit_length())
                cleared = entry * Lambda
                assert cleared.denominator == 1, f"Denominator {cleared.denominator} not cleared!"
            words_checked += 1

    # 2. Small-prime modular hitting list detects Amitsur-Levitzki standard polynomial S_4(x_0..x_3)
    #    (which vanishes identically on ALL 2x2 matrices over every commutative ring!)
    #    AND evaluates genuine noncommutative identities (Jacobi commutator identity) to 0!
    s4_formula = standard_polynomial_amitsur_levitzki(4)
    # Dimension d = 10 suffices to detect degree-4 multilinear S_4 (in fact ord_0(h_{S_4}) < 10)
    n4, d4 = 4, 12
    primes = next_primes_above(max(n4, d4), 10)
    e0 = [1] + [0] * (d4 - 1)

    s4_hits = 0
    jacobi_zeros = 0

    def comm(a: NCFormulaNode, b: NCFormulaNode) -> NCFormulaNode:
        return NCFormulaNode(
            "sub",
            left=NCFormulaNode("mul", left=a, right=b),
            right=NCFormulaNode("mul", left=b, right=a),
        )

    x0, x1, x2 = NCFormulaNode("var", 0), NCFormulaNode("var", 1), NCFormulaNode("var", 2)
    jacobi = NCFormulaNode(
        "add",
        left=NCFormulaNode("add", left=comm(x0, comm(x1, x2)), right=comm(x1, comm(x2, x0))),
        right=comm(x2, comm(x0, x1)),
    )

    for p in primes:
        T_mod = build_modular_hitting_tuple(n4, d4, p)
        v_s4 = s4_formula.eval_on_vector_mod_p(T_mod, e0, p)
        if any(val != 0 for val in v_s4):
            s4_hits += 1
        v_jac = jacobi.eval_on_vector_mod_p(T_mod, e0, p)
        assert all(val == 0 for val in v_jac), f"Jacobi identity non-zero mod {p}!"
        jacobi_zeros += 1

    assert s4_hits == len(primes), f"Expected all {len(primes)} primes > 12 to hit S_4, got {s4_hits}"

    return {
        "telescoping_denominator_law": {
            "n_vars": n_vars,
            "d_dim": d_dim,
            "words_verified": words_checked,
            "universal_lambda_bits": Lambda.bit_length(),
            "max_observed_raw_entry_denom_bits": max_raw_denom_bits,
            "unreduced_denominators_remaining": 0,
        },
        "small_prime_amitsur_levitzki_and_jacobi": {
            "primes_tested": primes,
            "s4_standard_polynomial_hits": s4_hits,
            "jacobi_identity_exact_zeros": jacobi_zeros,
        },
    }


def main() -> None:
    print("Running master verification suite for Two-Way Succinctness, Logspace Spectral & NC-PIT...")
    r1 = verify_theorem_1_1_binary_sakoda_sipser()
    print("  [PASS] Theorem 1.1 (Fixed-Binary-Alphabet 2NFA/1NFA Encodings & Block-Boundary Contraction)")
    r2 = verify_theorem_1_2_coin_clock_2pfa()
    print("  [PASS] Theorem 1.2 (Endmarker-Synchronized Coin-Clock 2PFA Exact Markov Verification)")
    r3 = verify_theorem_1_3_laplacian_and_roabp()
    print("  [PASS] Theorem 1.3 (Logspace Undirected/Eulerian Directed Laplacians & ROABP Witness Search)")
    r4 = verify_theorem_1_4_nc_modular_pit()
    print("  [PASS] Theorem 1.4 (Telescoping Factorial-LCM Law & Small-Prime Amitsur-Levitzki NC-PIT)")

    report = {
        "status": "ALL_VERIFICATIONS_PASSED",
        "theorem_1_1_binary_sakoda_sipser": r1,
        "theorem_1_2_probabilistic_2pfa": r2,
        "theorem_1_3_logspace_laplacian_roabp": r3,
        "theorem_1_4_nc_modular_pit": r4,
    }
    out_dir = ROOT / "results"
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / "verification_report.json"
    out_path.write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(f"Wrote verification report to {out_path}")


if __name__ == "__main__":
    main()

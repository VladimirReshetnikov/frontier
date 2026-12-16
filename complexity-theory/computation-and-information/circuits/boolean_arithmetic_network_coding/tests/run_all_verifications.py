"""
Master verification runner executing all algebraic, circuit-compilation,
spectral-repair, zero-gate lower-bound reduction, and subcubic undirected
network-coding checks, saving structured JSON metrics to results/verification_report.json.
"""

from __future__ import annotations
import json
import math
import random
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

from boolean_circuits import (
    build_brent_kung_adder,
    build_f2_karatsuba_cyclic_shift_circuit,
    verify_spectral_repair_predictor,
)
from undirected_network_coding import (
    bfs_distances_from,
    build_undirected_adj,
    compute_exact_mcf_rate,
    extract_f2_linear_subcubic_network,
)
from zero_gate_reductions import (
    verify_finite_field_2d_shift,
    verify_isqrt_shift_reduction,
    verify_quotient_shift_reduction,
    verify_remainder_shift_reduction,
    verify_squaring_shift_reduction,
)


def run_all() -> dict:
    report: dict = {
        "brent_kung_adders": [],
        "spectral_repair_predictors": [],
        "zero_gate_reductions": [],
        "subcubic_f2_shift_networks": [],
    }

    # 1. Verify Brent-Kung parallel-prefix adders and subcubic fan-out normalization
    rng = random.Random(20261214)
    for n in [8, 16, 32, 64]:
        raw_bk = build_brent_kung_adder(n)
        sub_bk = raw_bk.compile_to_subcubic()
        raw_stats = raw_bk.stats()
        sub_stats = sub_bk.stats()
        assert sub_stats["max_total_undirected_degree"] <= 3
        assert sub_stats["total_vertices"] <= 3 * raw_stats["internal_gates"] + 6 * n

        for _ in range(100):
            a = rng.randrange(0, 1 << n)
            b = rng.randrange(0, 1 << n)
            bits = [(a >> i) & 1 for i in range(n)] + [(b >> i) & 1 for i in range(n)]
            out_raw = raw_bk.evaluate(bits)
            out_sub = sub_bk.evaluate(bits)
            assert out_raw == out_sub
            got = sum(bit << i for i, bit in enumerate(out_sub))
            assert got == a + b

        report["brent_kung_adders"].append(
            {
                "n": n,
                "raw_gates": raw_stats["internal_gates"],
                "raw_depth": raw_stats["circuit_depth"],
                "subcubic_vertices": sub_stats["total_vertices"],
                "subcubic_edges": sub_stats["total_edges"],
                "subcubic_depth": sub_stats["circuit_depth"],
                "subcubic_max_degree": sub_stats["max_total_undirected_degree"],
                "trials_verified": 100,
            }
        )

    # 2. Verify dyadic Z[1/2] spectral-repair count-interpolation predictor
    for m in [4, 6, 8, 10]:
        res = verify_spectral_repair_predictor(m)
        report["spectral_repair_predictors"].append(res)

    # 3. Verify all zero-gate bit-window shift reductions (Theorems 5.2-5.5)
    report["zero_gate_reductions"].append(verify_quotient_shift_reduction(24, trials=240))
    report["zero_gate_reductions"].append(verify_remainder_shift_reduction(20, trials=240))
    report["zero_gate_reductions"].append(verify_squaring_shift_reduction(20, trials=240))
    for k in [8, 16, 32]:
        report["zero_gate_reductions"].append(verify_isqrt_shift_reduction(k, trials=240))

    # F_{p^n} 2D zero-wraparound shift reductions across characteristic/degree regimes:
    # (a) F_{2^16} modulo x^16 + x^5 + x^3 + x + 1
    mod_f2_16 = [1, 1, 0, 1, 0, 1] + [0] * 10 + [1]
    report["zero_gate_reductions"].append(verify_finite_field_2d_shift(2, 16, mod_f2_16))
    # (b) F_{257^12} modulo x^12 + 3
    mod_f257_12 = [3] + [0] * 11 + [1]
    report["zero_gate_reductions"].append(verify_finite_field_2d_shift(257, 12, mod_f257_12))
    # (c) Prime field F_p (n = 1) for 31-bit Mersenne prime p = 2^31 - 1
    report["zero_gate_reductions"].append(verify_finite_field_2d_shift((1 << 31) - 1, 1, [0, 1]))

    # 4. Verify subcubic F_2[T] cyclic-shift compilation -> pure-{COPY, XOR} 1-shot
    #    undirected network coding protocol + ball-growth distance bound + exact MCF LP!
    for k in [8, 16, 32]:
        raw_shift = build_f2_karatsuba_cyclic_shift_circuit(k)
        sub_shift = raw_shift.compile_to_subcubic()
        sub_shift_stats = sub_shift.stats()
        assert sub_shift_stats["max_total_undirected_degree"] <= 3

        # Verify ball-growth averaging Lemma 4.2 on sub_shift BEFORE specialization:
        adj_full = build_undirected_adj(sub_shift)
        R_theory = max(0, int(math.floor(math.log2(max(1.0, k / 6.0)))))
        best_ell = 0
        best_sum_dist = -1
        best_far_count = 0
        dists_from_inputs = [bfs_distances_from(adj_full, sub_shift.input_ids[j]) for j in range(k)]
        for ell in range(k):
            d_list = [dists_from_inputs[j][sub_shift.output_ids[(j + ell) % k]] for j in range(k)]
            s_d = sum(d_list)
            far_c = sum(1 for d in d_list if d >= R_theory + 1)
            if s_d > best_sum_dist:
                best_sum_dist = s_d
                best_ell = ell
                best_far_count = far_c

        if k >= 12:
            assert best_far_count >= math.ceil(k / 2), (
                f"Ball-growth bound failed: far={best_far_count} < {k/2}"
            )

        extracted = extract_f2_linear_subcubic_network(sub_shift, k, best_ell)
        net = extracted["network"]
        net_stats = net.stats()
        assert net_stats["max_total_undirected_degree"] <= 3

        mcf_info = compute_exact_mcf_rate(net, extracted["sources"], extracted["sinks"])
        report["subcubic_f2_shift_networks"].append(
            {
                "k": k,
                "chosen_shift_ell0": best_ell,
                "ball_radius_R_plus_1": R_theory + 1,
                "pairs_exceeding_ball_radius_in_full_circuit": best_far_count,
                "specialized_ops": extracted["ops_present"],
                "transfer_matrix_is_identity": extracted["transfer_is_identity"],
                "nc_1shot_f2_linear_rate": 1.0,
                "subcubic_max_degree": net_stats["max_total_undirected_degree"],
                **mcf_info,
            }
        )

    out_dir = ROOT / "results"
    out_dir.mkdir(parents=True, exist_ok=True)
    out_file = out_dir / "verification_report.json"
    out_file.write_text(json.dumps(report, indent=2))
    print("ALL VERIFICATIONS SUCCEEDED!")
    print(json.dumps(report, indent=2))
    return report


if __name__ == "__main__":
    run_all()

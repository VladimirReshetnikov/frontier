#!/usr/bin/env python3
"""Exhaustively verify the finite Boolean-quadratic inputs to the crossover.

Uses only the Python standard library. This is an independent truth-table
check of finite identities, not a proof of the asymptotic theorem.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations
from pathlib import Path
import json


def gf2_rank(rows):
    pivots = {}
    for row in rows:
        while row:
            p = row.bit_length() - 1
            if p in pivots:
                row ^= pivots[p]
            else:
                pivots[p] = row
                break
    return len(pivots)


def span(rows):
    result = {0}
    for row in rows:
        result |= {x ^ row for x in tuple(result)}
    return tuple(sorted(result))


def affine_subspace(support):
    if not support:
        return False
    base = support[0]
    translated = {x ^ base for x in support}
    return 0 in translated and all(
        (x ^ y) in translated for x in translated for y in translated
    )


def run_dimension(n):
    size = 1 << n
    pairs = list(combinations(range(n), 2))
    # First the genuinely quadratic monomials, then the linear monomials.
    basis = []
    for i, j in pairs:
        basis.append(sum(
            (((x >> i) & 1) & ((x >> j) & 1)) << x for x in range(size)
        ))
    for i in range(n):
        basis.append(sum(((x >> i) & 1) << x for x in range(size)))
    D = len(basis)
    assert D == n * (n + 1) // 2
    by_rank_weight = Counter()
    by_weight = Counter()
    minimum_words = []
    normal_groups = defaultdict(list)
    walsh_checks = 0
    support_checks = 0

    for coefficients in range(1, 1 << D):
        truth = 0
        c = coefficients
        while c:
            j = (c & -c).bit_length() - 1
            truth ^= basis[j]
            c &= c - 1
        assert truth & 1 == 0  # All functions vanish at the origin.
        weight = truth.bit_count()
        rows = [0] * n
        for j, (a, b) in enumerate(pairs):
            if (coefficients >> j) & 1:
                rows[a] ^= 1 << b
                rows[b] ^= 1 << a
        rank = gf2_rank(rows)
        assert rank % 2 == 0
        walsh_numerator = size - 2 * weight
        assert walsh_numerator == 0 or (
            walsh_numerator * walsh_numerator == (1 << (2 * n - rank))
        )
        walsh_checks += 1
        by_rank_weight[(rank, weight)] += 1
        by_weight[weight] += 1
        assert 4 * weight >= size
        if 4 * weight == size:
            support = [x for x in range(size) if (truth >> x) & 1]
            assert 0 not in support
            assert len(support) == 1 << (n - 2)
            assert affine_subspace(support)
            assert rank == 2
            support_checks += 1
            minimum_words.append(truth)
            normal_groups[span(rows)].append(truth)
        else:
            assert 8 * weight >= 3 * size

    planes = ((1 << n) - 1) * ((1 << n) - 2) // 6
    assert len(minimum_words) == 3 * planes
    assert len(normal_groups) == planes
    assert all(len(v) == 3 for v in normal_groups.values())
    result = {
        "n": n,
        "dimension": D,
        "nonzero_functions_checked": (1 << D) - 1,
        "walsh_identity_checks": walsh_checks,
        "minimum_support_fraction": "1/4",
        "minimum_word_count": len(minimum_words),
        "expected_3_times_gaussian_binomial": 3 * planes,
        "affine_minimum_support_checks": support_checks,
        "normal_plane_count": len(normal_groups),
        "nonminimum_population_gap_at_least_3_over_8": True,
        "weight_counts": {str(w): c for w, c in sorted(by_weight.items())},
        "polar_rank_and_weight_counts": [
            {"polar_rank": r, "weight": w, "count": c}
            for (r, w), c in sorted(by_rank_weight.items())
        ],
    }

    if n == 4:
        # One deterministically selected flat for each normal plane. This
        # is precisely the family used in the second-moment proof.
        chosen = [(normal, min(words)) for normal, words in sorted(normal_groups.items())]
        pair_types = Counter()
        correlations = set()
        for (U, truth_u), (V, truth_v) in combinations(chosen, 2):
            j = len(set(U) & set(V)).bit_length() - 1
            common = (truth_u & truth_v).bit_count()
            joint = Fraction(common, size)
            rho = (joint - Fraction(1, 16)) / Fraction(3, 16)
            correlations.add(rho)
            pair_types[(j, str(joint))] += 1
            if j == 0:
                assert joint == Fraction(1, 16)
            elif j == 1:
                assert joint in (0, Fraction(1, 8))
                assert rho <= Fraction(1, 3)
            else:
                raise AssertionError("Distinct normal planes have intersection 0 or 1.")
        neighbors = 3 * (((1 << (n - 1)) - 1) - 1)
        overlap_pairs = sum(c for (j, _), c in pair_types.items() if j == 1)
        assert 2 * overlap_pairs == planes * neighbors
        result["normal_pair_check"] = {
            "selected_flat_count": len(chosen),
            "unordered_pairs_checked": len(chosen) * (len(chosen) - 1) // 2,
            "neighbor_count_per_plane": neighbors,
            "pair_types": [
                {"normal_intersection_dimension": j,
                 "joint_inclusion_probability": prob,
                 "count": count}
                for (j, prob), count in sorted(pair_types.items())
            ],
            "observed_indicator_correlations": sorted(map(str, correlations)),
            "maximum_intersecting_correlation": "1/3",
        }
    return result


def main():
    output = {
        "status": "passed",
        "method": "exhaustive truth tables and independent binary Gaussian elimination",
        "dimensions": [run_dimension(n) for n in range(2, 6)],
        "scope": (
            "Verifies finite population support, Walsh, flat classification, "
            "and overlap identities. Does not computationally prove the asymptotic "
            "minimum-distance or crossover probability limits."
        ),
    }
    path = Path(__file__).resolve().parents[1] / "evidence" / "boolean_exact.json"
    path.write_text(json.dumps(output, indent=2) + "\n")
    print(json.dumps({
        "status": output["status"],
        "dimensions": [r["n"] for r in output["dimensions"]],
        "functions_checked": sum(r["nonzero_functions_checked"] for r in output["dimensions"]),
        "output": str(path),
    }, indent=2))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Exact rational checks of sharp Gaussian-moment fiber formulas.

Run from any directory; the structured report is written to standard output.
All assertions use integers or fractions.Fraction, never floating point.
The decimal values in the envelope table and example are display aids only.
"""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement
from math import prod
import json


def gb(q, n, r):
    if r < 0 or r > n:
        return 0
    x = F(1)
    for i in range(r):
        x *= F(q ** (n - i) - 1, q ** (r - i) - 1)
    assert x.denominator == 1
    return x.numerator


def c(q, r, j):
    return q ** ((r - j) * (r - j - 1) // 2) * gb(q, r, j)


def C(q, r):
    return F(prod(1 + q**i for i in range(r)), 2)


def a(q, k, n, j):
    return F(c(q, k, j) * (q ** (k - j) - 1), q ** (n - j) - 1)


def h(q, k, n, N):
    out = [F(0) for _ in range(N + 1)]
    for j in range(k):
        out[j] = (-1) ** (k - j) * a(q, k, n, j)
    out[n] = F(1, gb(q, n, k))
    return out


def coeff(q, k, N):
    # When N == k the moment constraints determine the complete law.
    if N == k:
        return F(0)
    assert 1 <= k < N
    return C(q, k) - sum(
        (a(q, k, N, j) for j in range(k) if (k - j) % 2 == 0), F(0)
    )


def tv(P, Q):
    assert len(P) == len(Q)
    return sum((abs(p - q) for p, q in zip(P, Q)), F(0)) / 2


def moment(q, P, r):
    return sum((p * gb(q, j, r) for j, p in enumerate(P)), F(0))


def trunc(q, ms, K, N):
    return [
        sum(((-1) ** (r - j) * c(q, r, j) * ms[r]
             for r in range(j, K + 1)), F(0)) if j <= K else F(0)
        for j in range(N + 1)
    ]


def probability(P):
    assert all(isinstance(p, F) for p in P)
    assert min(P) >= 0 and sum(P) == 1


def normalized(weights):
    total = sum(weights)
    assert total > 0
    return [F(w, total) for w in weights]


def noisy_bound(q, k, N, pm, qm):
    """The symmetric bound for arbitrary, possibly different moments.

    TV(P,Q) <= sum_{r=1}^{k-1} C_r |delta_r|
               + min(M_k(P),M_k(Q)) D_{q,k,N} + C_k |delta_k|.
    Here C_r = (1/2) prod_{i=0}^{r-1}(1+q^i).
    """
    return (
        sum((C(q, r) * abs(pm[r] - qm[r]) for r in range(1, k)), F(0))
        + min(pm[k], qm[k]) * coeff(q, k, N)
        + C(q, k) * abs(pm[k] - qm[k])
    )


def representative_pmfs(q, N):
    """Deterministic rational laws, including genuinely noisy near-target laws."""
    samples = {
        f"atom_{j}": [F(int(i == j)) for i in range(N + 1)]
        for j in range(N + 1)
    }
    profiles = {
        "uniform": [1 for j in range(N + 1)],
        "increasing": [j + 1 for j in range(N + 1)],
        "decreasing": [N + 1 - j for j in range(N + 1)],
        "quadratic": [(j + 1) ** 2 for j in range(N + 1)],
        "geometric": [q**j for j in range(N + 1)],
        "even_support": [int(j % 2 == 0) for j in range(N + 1)],
        "odd_support": [int(j % 2 == 1) for j in range(N + 1)],
        "modular": [1 + ((j + 1) * (j + q + 3)) % 17
                    for j in range(N + 1)],
    }
    samples.update({name: normalized(weights) for name, weights in profiles.items()})
    ms = [F(gb(q, N, r), q ** (N * r)) for r in range(N + 1)]
    target = trunc(q, ms, N, N)
    samples["nullity_square"] = target
    epsilon = F(1, q ** (N * N + N))
    for j in (0, N):
        samples[f"near_nullity_square_atom_{j}"] = [
            (1 - epsilon) * p + epsilon * F(int(i == j))
            for i, p in enumerate(target)
        ]
    for P in samples.values():
        probability(P)
    # Keep aliases for the report, but test each distinct probability law once.
    unique = {}
    for name, P in samples.items():
        unique.setdefault(tuple(P), []).append(name)
    return samples, [(names, list(P)) for P, names in unique.items()]


def rational_list(values):
    return [str(x) for x in values]


def main():
    counts = Counter()
    endpoint_example = None
    noisy_examples = []
    q_values = (2, 3, 4, 5)
    for q in q_values:
        for N in range(1, 11):
            named_samples, samples = representative_pmfs(q, N)
            counts["named_rational_pmfs"] += len(named_samples)
            counts["distinct_rational_pmfs"] += len(samples)
            max_k = min(5, N)
            sample_moments = [
                [moment(q, P, r) for r in range(max_k + 1)]
                for _, P in samples
            ]
            sample_pairs = [
                (i, j, tv(samples[i][1], samples[j][1]))
                for i, j in combinations(range(len(samples)), 2)
            ]
            for k in range(1, max_k + 1):
                counts["parameter_cases"] += 1
                if N == k:
                    counts["boundary_parameter_cases_N_equals_k"] += 1
                hs = [h(q, k, n, N) for n in range(k, N + 1)]
                for v in hs:
                    for r in range(k + 1):
                        assert moment(q, v, r) == int(r == k)
                        counts["signed_feature_moment_equalities"] += 1
                    assert sum(abs(x) for x in v) <= 2 * C(q, k)
                    counts["signed_feature_vectors"] += 1
                distances = [tv(x, y) for x, y in combinations_with_replacement(hs, 2)]
                counts["signed_feature_pair_distances"] += len(distances)
                assert max(distances) == coeff(q, k, N) == tv(hs[0], hs[-1])
                counts["signed_feature_diameter_equalities"] += 1
                if N == k + 1:
                    assert coeff(q, k, N) == C(q, k + 1) / gb(q, k + 1, k)
                    counts["adjacent_dimension_coefficient_equalities"] += 1

                if N > k:
                    delta = [x - y for x, y in zip(hs[0], hs[-1])]
                    D = coeff(q, k, N)
                    assert D > 0
                    assert sum(max(x, F(0)) for x in delta) == D
                    assert sum(max(-x, F(0)) for x in delta) == D
                    P = [max(x, F(0)) / D for x in delta]
                    Q = [max(-x, F(0)) / D for x in delta]
                    probability(P)
                    probability(Q)
                    assert all(p * z == 0 for p, z in zip(P, Q))
                    for r in range(k + 1):
                        assert moment(q, P, r) == moment(q, Q, r)
                        counts["normalized_endpoint_moment_equalities"] += 1
                    assert moment(q, P, k) == moment(q, Q, k) == 1 / D
                    assert tv(P, Q) == D * moment(q, P, k) == 1
                    counts["normalized_endpoint_sharpness_pairs"] += 1
                    if (q, N, k) == (2, 4, 2):
                        endpoint_example = {
                            "q": q, "N": N, "k": k,
                            "construction": "positive/negative parts of h_k-h_N, divided by D",
                            "positive_part_law": rational_list(P),
                            "negative_part_law": rational_list(Q),
                            "common_moments": rational_list(
                                [moment(q, P, r) for r in range(k + 1)]),
                            "sharp_coefficient": str(D), "tv": str(tv(P, Q)),
                        }

                for b in (N, N + 1, N + 3):
                    ms = [F(gb(q, N, r), q ** (b * r)) for r in range(k + 1)]
                    B = trunc(q, ms, k - 1, N)
                    Tk = trunc(q, ms, k, N)
                    assert min(B) >= 0 and min(Tk) >= 0
                    counts["nonnegative_truncated_inverses"] += 2
                    vertices = []
                    for v in hs:
                        P = [x + ms[k] * y for x, y in zip(B, v)]
                        probability(P)
                        for r in range(k + 1):
                            assert moment(q, P, r) == ms[r]
                            counts["uniform_vertex_moment_equalities"] += 1
                        vertices.append(P)
                        counts["uniform_fiber_vertices"] += 1
                    distances = [tv(x, y) for x, y in
                                 combinations_with_replacement(vertices, 2)]
                    counts["uniform_vertex_pair_distances"] += len(distances)
                    assert max(distances) == ms[k] * coeff(q, k, N)
                    counts["uniform_moment_fibers"] += 1

                for i, j, distance in sample_pairs:
                    pm, qm = sample_moments[i], sample_moments[j]
                    bound = noisy_bound(q, k, N, pm, qm)
                    assert distance <= bound
                    counts["noisy_inequality_pairs"] += 1
                    counts["noisy_pairs_k_equals_one"] += int(k == 1)
                    counts["noisy_pairs_N_equals_k"] += int(N == k)
                    different = pm[1:k + 1] != qm[1:k + 1]
                    counts["noisy_pairs_with_different_moments"] += int(different)
                    counts["noisy_pairs_with_different_kth_moments"] += int(pm[k] != qm[k])
                    counts["noisy_pairs_with_different_lower_moments"] += int(pm[1:k] != qm[1:k])
                    counts["noisy_pairs_with_zero_kth_moment"] += int(min(pm[k], qm[k]) == 0)
                    counts["noisy_exact_equalities"] += int(distance == bound)
                    counts["nonzero_noisy_bounds_below_one"] += int(
                        different and 0 < distance <= bound < 1)

                requested = {
                    (2, 1, 1): ("atom_0", "atom_1"),
                    (2, 2, 2): ("uniform", "increasing"),
                    (2, 6, 4): ("nullity_square", "near_nullity_square_atom_6"),
                    (3, 4, 2): ("modular", "geometric"),
                }
                if (q, N, k) in requested:
                    pn, qn = requested[q, N, k]
                    P, Q = named_samples[pn], named_samples[qn]
                    pm = [moment(q, P, r) for r in range(k + 1)]
                    qm = [moment(q, Q, r) for r in range(k + 1)]
                    bound = noisy_bound(q, k, N, pm, qm)
                    assert tv(P, Q) <= bound
                    noisy_examples.append({
                        "q": q, "N": N, "k": k, "P_profile": pn, "Q_profile": qn,
                        "P": rational_list(P), "Q": rational_list(Q),
                        "P_moments": rational_list(pm), "Q_moments": rational_list(qm),
                        "tv": str(tv(P, Q)), "noisy_bound": str(bound),
                        "slack": str(bound - tv(P, Q)),
                    })

    # Check that the noisy test set really includes different moments and
    # informative bounds, rather than only zero differences or bounds >= 1.
    assert counts["noisy_pairs_with_different_lower_moments"] > 0
    assert counts["nonzero_noisy_bounds_below_one"] > 0
    assert counts["noisy_pairs_k_equals_one"] > 0
    assert counts["noisy_pairs_N_equals_k"] > 0

    rows = []
    for k in range(1, 11):
        q = 2
        gamma = prod(F(q**i - 1, q**i) for i in range(1, k + 1))
        limit = C(q, k) * F(1, q ** (k * k)) / gamma
        rows.append({"k": k, "asymptotic_diameter": float(limit), "exact": str(limit)})

    q, N, b, k = 2, 12, 12, 4
    ms = [F(gb(q, N, r), q ** (b * r)) for r in range(k + 1)]
    B = trunc(q, ms, k - 1, N)
    P = [x + ms[k] * y for x, y in zip(B, h(q, k, k, N))]
    Q = [x + ms[k] * y for x, y in zip(B, h(q, k, N, N))]
    probability(P)
    probability(Q)
    assert all(moment(q, P, r) == moment(q, Q, r) == ms[r]
               for r in range(k + 1))
    assert tv(P, Q) == ms[k] * coeff(q, k, N)
    example = {
        "q": q, "rows": b, "columns": N, "moments_known": k,
        "moments": rational_list(ms), "left_vertex": rational_list(P),
        "right_vertex": rational_list(Q), "exact_diameter": str(tv(P, Q)),
        "diameter_float": float(tv(P, Q)), "coefficient": str(coeff(q, k, N)),
        "exact_checks_passed": True,
    }
    primary_checks = sum(counts[key] for key in (
        "signed_feature_vectors", "uniform_fiber_vertices",
        "normalized_endpoint_sharpness_pairs", "noisy_inequality_pairs"))
    report = {
        "status": "all exact rational checks passed",
        "arithmetic": "Python standard-library fractions.Fraction; floats only for display",
        "checks": primary_checks,
        "checks_definition": "sum of feature-vector, uniform-fiber-vertex, sharp-endpoint-pair, and noisy-pair cases",
        "check_ranges": {
            "q_values": list(q_values), "N_min": 1, "N_max": 10,
            "k_min": 1, "k_max": "min(5,N), inclusive",
            "signed_feature_tail_indices": "k through N, inclusive",
            "moments_in_identity_checks": "0 through k, inclusive",
            "rectangular_target_row_counts": "N, N+1, N+3",
            "noisy_profiles": "all distinct laws from atoms, uniform, increasing, decreasing, quadratic, geometric, even, odd, modular, square-matrix nullity, and two rational perturbations",
            "noisy_pairs": "all unordered distinct pairs for each (q,N,k)",
            "boundary_convention": "D(q,k,N)=0 when N=k; no normalized nonzero endpoint difference exists there",
            "extra_worked_example": {"q": 2, "N": 12, "k": 4},
        },
        "counts": dict(sorted(counts.items())),
        "noisy_bound_formula": "sum_{r=1}^{k-1} C(q,r)*abs(delta_r) + min(M_k(P),M_k(Q))*D(q,k,N) + C(q,k)*abs(delta_k)",
        "normalized_endpoint_example": endpoint_example,
        "noisy_examples": noisy_examples,
        "binary_square_limit_table": rows,
        "worked_example": example,
    }
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()

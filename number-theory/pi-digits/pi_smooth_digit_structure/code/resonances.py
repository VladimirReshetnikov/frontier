#!/usr/bin/env python3
"""Exact small resonance counts for sums of radix powers; no asymptotic tests.

Counters compute ordered-sum distributions without enumerating all ordered
tuples. Multisets identify trivial balanced relations and carry witnesses.
"""
from __future__ import annotations
import argparse
from collections import Counter
from itertools import combinations_with_replacement
import json
from math import factorial
from pathlib import Path


def multinomial_weight(indices: tuple[int, ...]) -> int:
    weight = factorial(len(indices))
    for count in Counter(indices).values():
        weight //= factorial(count)
    return weight


def exact_case(base: int, n: int, max_order: int = 4) -> dict:
    powers = [base**i for i in range(n)]
    distributions = [Counter({0: 1})]
    first_representations = [{0: ()}]
    trivial_energies = [1]
    balanced_witnesses = [[]]
    for order in range(1, max_order + 1):
        current = Counter()
        for value, multiplicity in distributions[-1].items():
            for power in powers:
                current[value + power] += multiplicity
        assert sum(current.values()) == n**order
        distributions.append(current)
        first = {}
        witnesses = []
        trivial = 0
        for indices in combinations_with_replacement(range(n), order):
            value = sum(powers[i] for i in indices)
            weight = multinomial_weight(indices)
            trivial += weight * weight
            if value in first:
                if len(witnesses) < 3:
                    witnesses.append({"sum": value, "left": list(first[value]), "right": list(indices)})
            else:
                first[value] = indices
        first_representations.append(first)
        trivial_energies.append(trivial)
        balanced_witnesses.append(witnesses)
    moments = []
    for r in range(max_order + 1):
        for s in range(max_order + 1):
            left, right = distributions[r], distributions[s]
            count = sum(multiplicity * right.get(value, 0) for value, multiplicity in left.items())
            row = {"r": r, "s": s, "R_rs": count}
            if r == s:
                trivial = trivial_energies[r]
                row.update({
                    "trivial_ordered_relations": trivial,
                    "nontrivial_ordered_relations": count - trivial,
                    "Gaussian_leading_term_factorial_r_times_N_pow_r": factorial(r) * n**r,
                    "difference_from_Gaussian_leading_term": count - factorial(r) * n**r,
                    "nontrivial_multiset_witnesses": balanced_witnesses[r],
                })
                assert count >= trivial
            elif count:
                value = next(value for value in left if value in right)
                row["one_unequal_order_witness"] = {
                    "sum": value,
                    "left": list(first_representations[r][value]),
                    "right": list(first_representations[s][value]),
                }
            if (r == 0) != (s == 0):
                assert count == 0
            moments.append(row)
    assert moments[0]["R_rs"] == 1
    return {
        "base": base,
        "N": n,
        "maximum_order_on_each_side": max_order,
        "definition": "R_rs counts ordered r-tuples and s-tuples in [0,N) with equal sums of base^index",
        "number_distinct_ordered_sum_values_by_order": [len(c) for c in distributions],
        "moments": moments,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path,
                        default=Path(__file__).resolve().parents[1] / "checks" / "resonances.json")
    args = parser.parse_args()
    result = {
        "scope": "Exact finite combinatorial counts; not a numerical verification of a Gaussian limit or an asymptotic error estimate.",
        "algorithm": "iterative convolution of integer Counters plus unordered-multiset enumeration",
        "cases": [exact_case(base, n) for base in (2, 3) for n in (4, 8, 16)],
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2) + "\n")
    print(f"Wrote {args.output}")
    print("base N R_22 R_33 R_44 nontrivial_balanced_3 nontrivial_balanced_4 R_12 R_13")
    for case in result["cases"]:
        rows = {(x["r"], x["s"]): x for x in case["moments"]}
        print(case["base"], case["N"], rows[2, 2]["R_rs"], rows[3, 3]["R_rs"],
              rows[4, 4]["R_rs"], rows[3, 3]["nontrivial_ordered_relations"],
              rows[4, 4]["nontrivial_ordered_relations"], rows[1, 2]["R_rs"], rows[1, 3]["R_rs"])


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Exact finite checks for orthogonal_poisson.tex.

Only Python's standard library is used. No random sampling is performed.
These checks support the finite identities used in the proof; they are not
a computer proof of its asymptotic estimates.

Run: python verify.py --output verification_results.json
"""

from __future__ import annotations

import argparse
from collections import Counter
from decimal import Decimal, localcontext
from itertools import product
import json
from math import isqrt
from pathlib import Path
import time


def parity(x: int) -> int:
    return x.bit_count() & 1


def rank(rows) -> int:
    pivots = {}
    for value in rows:
        while value:
            pivot = value.bit_length() - 1
            if pivot in pivots:
                value ^= pivots[pivot]
            else:
                pivots[pivot] = value
                break
    return len(pivots)


def basis(vectors) -> tuple[int, ...]:
    pivots = {}
    for value in vectors:
        while value:
            pivot = value.bit_length() - 1
            if pivot in pivots:
                value ^= pivots[pivot]
            else:
                pivots[pivot] = value
                break
    return tuple(pivots.values())


def span(vectors) -> frozenset[int]:
    values = {0}
    for value in vectors:
        values |= {x ^ value for x in values}
    return frozenset(values)


def all_subspaces(m: int) -> list[tuple[int, ...]]:
    seen = {frozenset({0})}
    pending = [frozenset({0})]
    while pending:
        current = pending.pop()
        for value in range(1, 1 << m):
            if value in current:
                continue
            enlarged = current | {x ^ value for x in current}
            if enlarged not in seen:
                seen.add(enlarged)
                pending.append(enlarged)
    return sorted((basis(sorted(s)) for s in seen), key=lambda b: (len(b), b))


def intersection_dimension(vectors, mask: int) -> int:
    count = sum((v & ~mask) == 0 for v in span(vectors))
    assert count and count & (count - 1) == 0
    return count.bit_length() - 1


def defect(vectors, mask: int) -> int:
    return rank(tuple(vectors) + tuple(v & mask for v in vectors)) - len(vectors)


def check_projection_identities() -> dict:
    m = 4
    full = (1 << m) - 1
    spaces = all_subspaces(m)
    assert len(spaces) == 67
    formula_checks = 0
    product_checks = 0
    for vectors in spaces:
        h = len(vectors)
        defects = [defect(vectors, mask) for mask in range(1 << m)]
        for mask in range(1 << m):
            rhs = h - intersection_dimension(vectors, mask)
            rhs -= intersection_dimension(vectors, full ^ mask)
            assert defects[mask] == rhs
            assert defects[mask] == defects[full ^ mask]
            formula_checks += 1
            for other in range(1 << m):
                assert defects[mask & other] <= defects[mask] + defects[other]
                product_checks += 1

    entropy_checks = 0
    positive_separation_checks = 0
    for blocks, row_count in [((1, 2, 4), 4), ((3, 12), 3)]:
        c = len(blocks)
        dimension = sum(mask.bit_count() for mask in blocks)
        masks = [sum(blocks[i] for i in range(c) if bits >> i & 1)
                 for bits in range(1 << c)]
        transverse = [b for b in all_subspaces(dimension)
                      if all(intersection_dimension(b, mask) == 0 for mask in blocks)]
        for word in product(range(1 << c), repeat=row_count):
            delta = min(sum(((bits >> i) ^ (bits >> j)) & 1 for bits in word)
                        for i in range(c) for j in range(i + 1, c))
            for vectors in transverse:
                total = sum(defect(vectors, masks[bits]) for bits in word)
                assert c * (c - 1) * total >= delta * len(vectors)
                entropy_checks += 1
                positive_separation_checks += int(delta > 0 and len(vectors) > 0)
    return {
        "subspaces_of_F2_4": len(spaces),
        "defect_formula_and_complement_checks": formula_checks,
        "projection_product_subadditivity_checks": product_checks,
        "separation_entropy_checks": entropy_checks,
        "positive_separation_nonzero_subspace_checks": positive_separation_checks,
        "passed": True,
    }


def check_relation_counts() -> dict:
    m = 4
    full = (1 << m) - 1
    masks = (0, 3, 12, 15)
    spaces = all_subspaces(m)
    row_checks = 0
    word_checks = 0
    for vectors in spaces:
        h = len(vectors)
        counts = []
        for mask in masks:
            admissible = 0
            for z in range(1 << m):
                x, y = z & mask, z & (full ^ mask)
                if all(parity(x & v) == parity(y & v) == 0 for v in vectors):
                    admissible += 1
            exponent = m - h - defect(vectors, mask)
            assert admissible == 1 << exponent
            counts.append(admissible)
            row_checks += 1
        for word in product(range(len(masks)), repeat=3):
            actual = 1
            for i in word:
                actual *= counts[i]
            exponent = 3 * (m - h) - sum(defect(vectors, masks[i]) for i in word)
            assert actual == 1 << exponent
            word_checks += 1
    return {"exact_row_counts": row_checks, "exact_three_row_counts": word_checks,
            "passed": True}


def outer_code(z: int, m: int) -> int:
    result = 0
    position = 0
    for i in range(m):
        for j in range(i, m):
            result |= ((z >> i & 1) & (z >> j & 1)) << position
            position += 1
    return result


def check_gram_fourier() -> dict:
    examples = [(2, (0,)), (2, (1, 2)), (2, (1, 1, 0)),
                (3, (1,)), (3, (1, 2)), (3, (1, 2, 4)),
                (3, (0, 3, 5)), (3, (7, 7, 7))]
    inversion_checks = 0
    total_configurations = 0
    for m, masks in examples:
        full = (1 << m) - 1
        d = m * (m + 1) // 2
        contributions = [[outer_code(z & mask, m) ^ outer_code(z & (full ^ mask), m)
                          for z in range(1 << m)] for mask in masks]
        distribution = Counter({0: 1})
        for values in contributions:
            updated = Counter()
            for previous, multiplicity in distribution.items():
                for value in values:
                    updated[previous ^ value] += multiplicity
            distribution = updated
        transforms = []
        for character in range(1 << d):
            fourier_product = 1
            for values in contributions:
                fourier_product *= sum(1 - 2 * parity(character & v) for v in values)
            direct = sum(count * (1 - 2 * parity(character & value))
                         for value, count in distribution.items())
            assert direct == fourier_product
            transforms.append(direct)
        for target in range(1 << d):
            numerator = sum(value * (1 - 2 * parity(character & target))
                            for character, value in enumerate(transforms))
            assert numerator == (1 << d) * distribution[target]
            inversion_checks += 1
        total_configurations += 1 << (m * len(masks))

    gauss_checks = 0
    affine_spaces_checked = 0
    for m in (1, 2, 3, 4):
        d = m * (m + 1) // 2
        spaces = all_subspaces(m) if m <= 3 else [tuple(1 << i for i in range(m))]
        for vectors in spaces:
            homogeneous = span(vectors)
            remaining = set(range(1 << m))
            while remaining:
                shift = min(remaining)
                affine = {shift ^ v for v in homogeneous}
                remaining -= affine
                affine_spaces_checked += 1
                for character in range(1 << d):
                    def q(z):
                        return parity(character & outer_code(z, m))
                    polar_rows = []
                    for a in vectors:
                        polar_rows.append(sum((q(a ^ b) ^ q(a) ^ q(b)) << j
                                              for j, b in enumerate(vectors)))
                    rho = rank(polar_rows)
                    assert rho % 2 == 0
                    signed_sum = sum(1 - 2 * q(z) for z in affine)
                    assert signed_sum == 0 or signed_sum * signed_sum == 1 << (2 * len(vectors) - rho)
                    gauss_checks += 1
    return {"gram_mask_examples": len(examples),
            "enumerated_row_configurations": total_configurations,
            "exact_fourier_inversion_coordinates": inversion_checks,
            "affine_spaces_checked": affine_spaces_checked,
            "quadratic_gauss_sum_checks": gauss_checks,
            "passed": True}


def orthogonal_columns(n: int):
    odd = tuple(v for v in range(1 << n) if parity(v))

    def extend(columns, available):
        if len(columns) == n:
            yield columns
            return
        for value in available:
            following = tuple(v for v in available if parity(value & v) == 0)
            yield from extend(columns + (value,), following)

    yield from extend((), odd)


def check_orthogonal_groups(max_n: int) -> dict:
    expected_orders = {1: 1, 2: 2, 3: 6, 4: 48, 5: 720, 6: 23040}
    expected_even_saturation = {2: 1, 4: 9, 6: 225}
    summaries = []
    principal_blocks_checked = 0
    for n in range(1, max_n + 1):
        full = (1 << n) - 1
        threshold = isqrt(n)
        maximum_counts = Counter()
        threshold_pair_counts = Counter()
        order = 0
        for columns in orthogonal_columns(n):
            order += 1
            rows = tuple(sum((columns[j] >> i & 1) << j for j in range(n))
                         for i in range(n))
            assert all(parity(rows[i] & rows[j]) == (i == j)
                       for i in range(n) for j in range(n))
            assert all(parity(row) == 1 for row in rows)
            nullities = [0] * (1 << n)
            for support in range(1 << n):
                block = (rows[i] & support for i in range(n) if support >> i & 1)
                nullities[support] = support.bit_count() - rank(block)
            assert all(nullities[s] == nullities[full ^ s] for s in range(1 << n))
            maximum = max(nullities)
            assert maximum <= n // 2
            maximum_counts[maximum] += 1
            # Exactly one of S and its complement omits the last coordinate.
            z_value = sum(nullities[s] >= threshold for s in range(1 << (n - 1)))
            threshold_pair_counts[z_value] += 1
            principal_blocks_checked += 1 << n
        assert order == expected_orders[n]
        if n % 2 == 0:
            assert maximum_counts[n // 2] == expected_even_saturation[n]
        summaries.append({
            "n": n,
            "group_order": order,
            "maximum_nullity_histogram": dict(sorted(maximum_counts.items())),
            "threshold_r": threshold,
            "complementary_pair_count_histogram": dict(sorted(threshold_pair_counts.items())),
        })
        print(f"exact O_{n}: {order} matrices; max-nullity counts {dict(sorted(maximum_counts.items()))}", flush=True)
    return {"all_matrices_enumerated_through_n": max_n,
            "principal_blocks_checked": principal_blocks_checked,
            "groups": summaries, "passed": True}


def constants() -> dict:
    with localcontext() as context:
        context.prec = 60
        gamma = Decimal(1)
        for j in range(1, 241):
            gamma *= 1 - Decimal(2) ** (-j)
        rows = []
        for t in range(-3, 4):
            lam = Decimal(2) ** (t - 1) / gamma
            probability = 1 - (-lam).exp()
            rows.append({"t": t, "poisson_mean": str(lam),
                         "limiting_probability_max_equals_r": str(probability)})
        return {"gamma_product_240_terms": str(gamma),
                "omitted_product_absolute_error_at_most": str(Decimal(2) ** (-240)),
                "decimal_working_precision": 60, "table": rows}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("verification_results.json"))
    parser.add_argument("--max-n", type=int, default=6, choices=range(1, 7))
    args = parser.parse_args()
    start = time.monotonic()
    result = {
        "purpose": "Exact finite identity and group checks, not a proof of asymptotic convergence",
        "random_sampling": False,
        "projection_defects": check_projection_identities(),
        "relation_strata": check_relation_counts(),
        "gram_fourier": check_gram_fourier(),
        "orthogonal_enumeration": check_orthogonal_groups(args.max_n),
        "constants": constants(),
        "all_checks_passed": True,
        "elapsed_seconds": round(time.monotonic() - start, 3),
    }
    args.output.write_text(json.dumps(result, indent=2) + "\n")
    print(f"All exact checks passed. Results: {args.output}")


if __name__ == "__main__":
    main()

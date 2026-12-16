"""Deterministic finite checks for summary_transforms.py (standard library only)."""

from __future__ import annotations

import argparse
import json
from collections import Counter
from itertools import product
from math import comb, log2
from pathlib import Path
from random import Random

from summary_transforms import (
    BALANCED_A, BALANCED_B, BALANCED_C, C, U, V, apply_point_increment,
    balanced_tensor_transform, binomial_retained_mass, binomial_weight_levels,
    cache_heaviest, coordinate_owners, duplication_kernel, grouped_matrix,
    grouped_walsh, in_rref_span, kronecker, matmul, matvec, projective_profile,
    rank_mod, retained_mass, rref_subspaces, subcube_marginals,
    tensor_C_groups, tensor_duplication_groups, tensor_power, walsh_matrix,
)


def check_grouped_reference() -> dict:
    rng = Random(20261213)
    examples = 0
    for t in range(1, 4):
        for batches in range(1, 4):
            group_count = batches * (1 << t)
            for _ in range(5):
                weights = [rng.randrange(1, 6) for _ in range(group_count)]
                groups = []
                cursor = 0
                for weight in weights:
                    groups.append(tuple(range(cursor, cursor + weight)))
                    cursor += weight
                values = [rng.randrange(-30, 31) for _ in range(cursor)]
                matrix = grouped_matrix(groups, cursor, t)
                for modulus in (None, 3, 5):
                    expected = matvec(matrix, values, modulus)
                    for budget in range(group_count + 1):
                        cached = cache_heaviest(values, groups, budget, modulus)
                        result = grouped_walsh(values, groups, t, cached, modulus)
                        assert result.outputs == expected
                        assert result.residual_input_mass == retained_mass(weights, budget)
                        assert result.aggregation_gates == result.residual_input_mass - (group_count - budget)
                        assert result.walsh_gates == group_count * t
                        offline_cache_gates = sum(weights[index] - 1 for index in cached)
                        assert offline_cache_gates + result.aggregation_gates == sum(weights) - group_count
                        examples += 1
    return {"transform_cache_cases": examples, "offline_plus_online_aggregation_identities": examples, "arithmetic": ["integers", "F3", "F5"]}


def check_tensor_groups() -> dict:
    rng = Random(3344)
    products_checked = 0
    transform_cases = 0
    for s in range(5):
        for t in range(4):
            groups = tensor_C_groups(s, t)
            group_count = 1 << (s + t)
            input_count = (3 ** s) * (1 << t)
            assert len(groups) == group_count
            expected_weights = [1 << (s - label.bit_count()) for label in range(1 << s) for _ in range(1 << t)]
            assert [len(group) for group in groups] == expected_weights
            matrix = grouped_matrix(groups, input_count, t)
            explicit_tensor = kronecker(tensor_power(C, s), walsh_matrix(t))
            assert matrix == explicit_tensor
            products_checked += 1
            values = [rng.randrange(-12, 13) for _ in range(input_count)]
            expected = matvec(explicit_tensor, values)
            budgets = sorted({0, group_count // 5, group_count // 2, group_count - 1, group_count})
            for budget in budgets:
                result = grouped_walsh(values, groups, t, cache_heaviest(values, groups, budget))
                assert result.outputs == expected
                assert result.residual_input_mass == binomial_retained_mass(s, t, budget)
                transform_cases += 1
    return {"Kronecker_matrix_identities": products_checked, "cached_tensor_transforms": transform_cases}


def check_binomial_mass() -> dict:
    cases = 0
    for s in range(10):
        for t in range(4):
            weights = [1 << (s - label.bit_count()) for label in range(1 << s) for _ in range(1 << t)]
            assert sum(weights) == (3 ** s) * (1 << t)
            assert Counter(weights) == dict(binomial_weight_levels(s, t))
            sorted_weights = sorted(weights, reverse=True)
            mass = sum(weights)
            for budget in range(len(weights) + 1):
                actual = binomial_retained_mass(s, t, budget)
                assert actual == mass
                if budget < len(weights):
                    assert actual - binomial_retained_mass(s, t, budget + 1) == sorted_weights[budget]
                    mass -= sorted_weights[budget]
                cases += 1

    # Large dimensions are checked using independent cumulative level sums,
    # without constructing a list of exponentially many groups.
    large_cases = 0
    for s, t in ((40, 12), (100, 3), (256, 20)):
        groups = 1 << (s + t)
        input_count = (3 ** s) * (1 << t)
        previous_budget = 0
        previous_mass = input_count
        for level in range(s + 1):
            multiplicity = (1 << t) * comb(s, level)
            weight = 1 << (s - level)
            for local in sorted({0, multiplicity // 2, multiplicity}):
                budget = previous_budget + local
                assert binomial_retained_mass(s, t, budget) == previous_mass - local * weight
                large_cases += 1
            previous_budget += multiplicity
            previous_mass -= multiplicity * weight
        assert previous_budget == groups and previous_mass == 0
    return {"all_budgets_small_profiles": cases, "large_profile_boundary_checks": large_cases}


def check_d31_example() -> dict:
    """Check the explicit a=2/5, kappa=1/6, d=31 example using integers."""
    rng = Random(310005)
    matrix_checks = 0
    transform_checks = 0
    kernel = duplication_kernel(31)
    for s in range(3):
        for t in range(3):
            groups = tensor_duplication_groups(s, t, 31)
            weights = [len(group) for group in groups]
            input_count = (32 ** s) * (1 << t)
            expected_weights = [31 ** (s - label.bit_count()) for label in range(1 << s) for _ in range(1 << t)]
            assert weights == expected_weights
            explicit_tensor = kronecker(tensor_power(kernel, s), walsh_matrix(t))
            assert grouped_matrix(groups, input_count, t) == explicit_tensor
            matrix_checks += 1
            values = [rng.randrange(-9, 10) for _ in range(input_count)]
            for modulus in (None, 3, 5):
                expected = matvec(explicit_tensor, values, modulus)
                for budget in sorted({0, len(groups) // 3, len(groups) - 1, len(groups)}):
                    result = grouped_walsh(values, groups, t, cache_heaviest(values, groups, budget, modulus), modulus)
                    assert result.outputs == expected
                    assert result.residual_input_mass == binomial_retained_mass(s, t, budget, 31)
                    transform_checks += 1

    complete_budget_checks = 0
    for s in range(9):
        weights = sorted((31 ** (s - label.bit_count()) for label in range(1 << s)), reverse=True)
        mass = sum(weights)
        for budget in range(len(weights) + 1):
            assert binomial_retained_mass(s, 0, budget, 31) == mass
            if budget < len(weights):
                mass -= weights[budget]
            complete_budget_checks += 1

    # With h=h_2(2/5), delta=(1-h)/6 and
    # rho=(h+(3/5)log_2(31)-1)/6, these strict integer comparisons
    # certify the desired signs without a floating-point assumption.
    delta_left, delta_right = 5 ** 5, (2 ** 7) * (3 ** 3)
    rho_left, rho_right = (5 ** 5) * (31 ** 3), (2 ** 22) * (3 ** 3)
    assert delta_left < delta_right
    assert rho_left < rho_right

    cutoff_checks = 0
    tail_bound_checks = 0
    for s in (1, 2, 3, 4, 5, 10, 20, 40, 80, 160, 320):
        k = (2 * s) // 5
        cached_types = sum(comb(s, j) for j in range(k + 1))
        residual = sum(comb(s, j) * (31 ** (s - j)) for j in range(k + 1, s + 1))
        assert residual == binomial_retained_mass(s, 0, cached_types, 31)
        assert sum(comb(s, j) * (31 ** (s - j)) for j in range(s + 1)) == 32 ** s
        # Dividing by 32**s gives precisely the upper tail of Bin(s,1/32).
        # Dividing cached_types by 2**s gives a lower tail of Bin(s,1/2).
        cutoff_checks += 1
        # Exact finite checks of the relevant Chernoff bounds.  Raising to
        # the fifth power avoids every irrational exponent.
        assert (cached_types ** 5) * (delta_right ** s) <= (2 ** (5 * s)) * (delta_left ** s)
        assert (residual ** 5) * (delta_right ** s) <= (2 ** (5 * s)) * (rho_left ** s)
        # t=2**(6*s) yields sqrt(t)=2**(3*s), and H per Walsh coordinate
        # is 2**s.  This checks residual/H < sqrt(t) exactly.
        assert residual < 2 ** (4 * s)
        tail_bound_checks += 3

    return {
        "d": 31, "cutoff": "a=2/5", "axis_scale": "s=floor(log2(t)/6)",
        "input_mass_binomial_bias": "1/32", "cache_fraction_binomial_bias": "1/2",
        "Kronecker_matrix_identities": matrix_checks,
        "cached_transform_checks": transform_checks,
        "complete_budget_checks": complete_budget_checks,
        "large_implicit_cutoff_identities": cutoff_checks,
        "exact_tail_bound_checks": tail_bound_checks,
        "integer_certificates": {
            "delta_positive": {"left_5_to_5": delta_left, "right_2_to_7_times_3_to_3": delta_right, "strict_inequality": True},
            "rho_below_half": {"left_5_to_5_times_31_to_3": rho_left, "right_2_to_22_times_3_to_3": rho_right, "strict_inequality": True},
        },
        "illustrative_decimal_values_not_used_as_certificates": {
            "delta": log2(delta_right / delta_left) / 30,
            "rho": log2(rho_left / delta_right) / 30,
        },
    }


def check_point_updates() -> dict:
    rng = Random(714721)
    updates = 0
    cache_additions = 0
    transform_checks = 0
    for t in range(1, 4):
        for batches in range(1, 3):
            group_count = batches * (1 << t)
            weights = [rng.randrange(1, 7) for _ in range(group_count)]
            groups = []
            cursor = 0
            for weight in weights:
                groups.append(tuple(range(cursor, cursor + weight)))
                cursor += weight
            owners = coordinate_owners(groups, cursor)
            matrix = grouped_matrix(groups, cursor, t)
            initial_values = [rng.randrange(-10, 11) for _ in range(cursor)]
            for modulus in (None, 3, 5):
                for budget in sorted({0, group_count // 3, group_count}):
                    values = list(initial_values)
                    cached = cache_heaviest(values, groups, budget, modulus)
                    cached_keys = set(cached)
                    for _ in range(25):
                        coordinate = rng.randrange(cursor)
                        increment = rng.randrange(-12, 13)
                        additional = apply_point_increment(values, cached, owners, coordinate, increment, modulus)
                        assert additional == int(owners[coordinate] in cached_keys)
                        assert additional in (0, 1)
                        assert cached == cache_heaviest(values, groups, budget, modulus)
                        result = grouped_walsh(values, groups, t, cached, modulus)
                        assert result.outputs == matvec(matrix, values, modulus)
                        updates += 1
                        cache_additions += additional
                        transform_checks += 1
    return {
        "point_updates": updates, "rechecked_transforms": transform_checks,
        "additional_cache_additions": cache_additions,
        "maximum_additional_cache_additions_per_update": 1,
        "scope": "Excludes the raw-data update and fixed routing-metadata access",
    }


def check_balanced_kernel() -> dict:
    from itertools import combinations

    rng = Random(321221)
    factorization_checks = 0
    local_pair_checks = 0
    tensor_transform_checks = 0
    coordinate_minor_checks = 0
    product_basis_checks = 0
    density_subset_checks = 0
    density_subspace_checks = 0
    for modulus in (None, 3, 5):
        expected_a = tuple(tuple(value if modulus is None else value % modulus for value in row) for row in BALANCED_A)
        assert matmul(BALANCED_B, BALANCED_C, modulus) == expected_a
        factorization_checks += 1
        for left, right in combinations(range(3), 2):
            determinant = BALANCED_C[0][left] * BALANCED_C[1][right] - BALANCED_C[0][right] * BALANCED_C[1][left]
            assert determinant in (-1, 1)
            if modulus is not None:
                assert determinant % modulus
            local_pair_checks += 1
        for s in range(4):
            a_power = tensor_power(BALANCED_A, s)
            b_power = tensor_power(BALANCED_B, s)
            c_power = tensor_power(BALANCED_C, s)
            target = tuple(tuple(value if modulus is None else value % modulus for value in row) for row in a_power)
            assert matmul(b_power, c_power, modulus) == target
            factorization_checks += 1
            for t in range(3):
                n = (3 ** s) * (1 << t)
                rank = 1 << (s + t)
                full = kronecker(a_power, walsh_matrix(t))
                values = [rng.randrange(-7, 8) for _ in range(n)]
                result = balanced_tensor_transform(values, s, t, modulus)
                assert result.outputs == matvec(full, values, modulus)
                assert result.compression_gates == 2 * (n - rank)
                assert result.expansion_gates == n - rank
                assert result.walsh_gates == rank * t
                assert result.total_gates == 3 * (n - rank) + rank * t
                tensor_transform_checks += 1
                # Local rows {0,1} and columns {0,2} produce I_2.  Their
                # product restriction must give I_(2**s) tensor Walsh_t.
                selected_rows = []
                selected_columns = []
                for digits in product((0, 1), repeat=s):
                    row_index = 0
                    column_index = 0
                    for digit in digits:
                        row_index = 3 * row_index + digit
                        column_index = 3 * column_index + 2 * digit
                    for tail in range(1 << t):
                        selected_rows.append(row_index * (1 << t) + tail)
                        selected_columns.append(column_index * (1 << t) + tail)
                minor = tuple(tuple(full[row][column] for column in selected_columns) for row in selected_rows)
                assert minor == kronecker(identity(1 << s), walsh_matrix(t))
                coordinate_minor_checks += 1

    for prime in (3, 5):
        for s in range(4):
            c_power = tensor_power(BALANCED_C, s)
            n = 3 ** s
            rank = 1 << s
            assert rank_mod(c_power, prime) == rank
            incidence = [0] * n
            local_pairs = tuple(combinations(range(3), 2))
            product_bases = tuple(product(local_pairs, repeat=s))
            for pairs in product_bases:
                indices = []
                for digits in product(*pairs):
                    index = 0
                    for digit in digits:
                        index = 3 * index + digit
                    indices.append(index)
                    incidence[index] += 1
                submatrix = tuple(tuple(row[column] for column in indices) for row in c_power)
                assert len(indices) == rank and rank_mod(submatrix, prime) == rank
                product_basis_checks += 1
            assert len(product_bases) == n
            assert incidence == [rank] * n
            if s <= 2:
                for mask in range(1 << n):
                    indices = [index for index in range(n) if (mask >> index) & 1]
                    submatrix = tuple(tuple(row[column] for column in indices) for row in c_power)
                    assert n * rank_mod(submatrix, prime) >= rank * len(indices)
                    density_subset_checks += 1
                columns = tuple(tuple(c_power[row][column] for row in range(rank)) for column in range(n))
                for basis in rref_subspaces(rank, prime):
                    covered = sum(in_rref_span(column, basis, prime) for column in columns)
                    assert rank * covered <= len(basis) * n
                    density_subspace_checks += 1
    return {
        "kernel": [list(row) for row in BALANCED_A],
        "factorization_and_tensor_factorization_checks": factorization_checks,
        "local_column_pair_determinants": local_pair_checks,
        "exact_balanced_tensor_transforms": tensor_transform_checks,
        "Fourier_coordinate_minor_checks": coordinate_minor_checks,
        "Cartesian_column_basis_checks": product_basis_checks,
        "all_small_column_subset_density_checks": density_subset_checks,
        "all_small_subspace_density_checks": density_subspace_checks,
        "exact_reference_gate_formula": "3*(N-R) + R*t; the middle Walsh backend is classical",
        "arithmetic": ["integers", "F3", "F5"],
    }


def identity(dimension: int) -> tuple[tuple[int, ...], ...]:
    return tuple(tuple(int(i == j) for j in range(dimension)) for i in range(dimension))


def check_arbitrary_subspace_cover() -> dict:
    counts_by_dimension = {}
    weighted_checks = 0
    basis_checks = 0
    expected_subspaces = {1: [1, 1], 2: [1, 4, 1], 3: [1, 13, 13, 1], 4: [1, 40, 130, 40, 1]}
    for dimension in range(1, 5):
        spaces = tuple(rref_subspaces(dimension, 3))
        by_rank = Counter(map(len, spaces))
        assert [by_rank[rank] for rank in range(dimension + 1)] == expected_subspaces[dimension]
        assert len(set(spaces)) == len(spaces)
        counts_by_dimension[str(dimension)] = {"total": len(spaces), "by_rank": dict(sorted(by_rank.items()))}
        changes_of_basis = [identity(dimension)]
        changes_of_basis.append(tuple(tuple(int(i <= j) for j in range(dimension)) for i in range(dimension)))
        if dimension in (2, 4):
            changes_of_basis.append(walsh_matrix(dimension.bit_length() - 1))
        if dimension == 4:
            changes_of_basis.append(kronecker(identity(2), walsh_matrix(1)))
        for transform in changes_of_basis:
            assert projective_profile(transform)["rank"] == dimension
            columns = tuple(tuple(transform[row][column] % 3 for row in range(dimension)) for column in range(dimension))
            for basis in spaces:
                covered = tuple(index for index, column in enumerate(columns) if in_rref_span(column, basis, 3))
                assert len(covered) <= len(basis)
                basis_checks += 1
                for weights in product((1, 2, 3), repeat=dimension):
                    covered_mass = sum(weights[index] for index in covered)
                    best_mass = sum(sorted(weights, reverse=True)[:len(basis)])
                    assert covered_mass <= best_mass
                    # Equivalently, any dimension-b span leaves at least the
                    # sum of all but the b largest independent column groups.
                    assert sum(weights) - covered_mass >= retained_mass(weights, len(basis))
                    weighted_checks += 1
    return {
        "field": "F3", "all_subspaces": counts_by_dimension,
        "subspace_basis_cover_checks": basis_checks,
        "weighted_subspace_cover_checks": weighted_checks,
        "tested_weights_per_group": [1, 2, 3],
    }


def check_subcube_circuits() -> dict:
    rng = Random(379)
    output_checks = 0
    gate_checks = 0
    profiles = []
    for m in range(8):
        for _ in range(4):
            values = [rng.randrange(-50, 51) for _ in range(1 << m)]
            for modulus in (None, 3):
                table, gates = subcube_marginals(values, m, modulus)
                assert len(table) == 3 ** m
                assert gates == 3 ** m - 2 ** m
                gate_checks += 1
                for face, actual in table.items():
                    expected = 0
                    for index, value in enumerate(values):
                        bits = tuple((index >> (m - axis - 1)) & 1 for axis in range(m))
                        if all(choice == 2 or choice == bit for choice, bit in zip(face, bits)):
                            expected += value
                    if modulus is not None:
                        expected %= modulus
                    assert actual == expected
                    output_checks += 1

    for m in range(5):
        v_power = tensor_power(V, m)
        u_power = tensor_power(U, m)
        v_profile = projective_profile(v_power)
        u_profile = projective_profile(u_power)
        assert v_profile == {"nonzero_columns": 2 ** m, "projective_rows": 3 ** m, "rank": 2 ** m}
        assert u_profile == {"nonzero_columns": 2 ** m, "projective_rows": 2 ** m, "rank": 2 ** m}
        for row in u_power:
            assert sum(value != 0 for value in row) == 1
        profiles.append({"m": m, "V": v_profile, "U": u_profile, "optimal_V_gates": 3 ** m - 2 ** m, "optimal_U_gates": 0})
    return {"explicit_output_comparisons": output_checks, "exact_gate_count_checks": gate_checks, "projective_examples": profiles}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--json", type=Path, help="Write the deterministic check record to this path")
    arguments = parser.parse_args()
    report = {
        "status": "PASS", "seed_policy": "Fixed deterministic seeds in source",
        "scope": "Finite checks of reference identities; not a proof of the imported asymptotic circuit theorem",
        "reference_backend": "Classical Walsh butterfly, exactly H*t binary linear gates",
        "grouped_reference": check_grouped_reference(),
        "tensor_groups": check_tensor_groups(),
        "binomial_mass": check_binomial_mass(),
        "d31_example": check_d31_example(),
        "point_updates": check_point_updates(),
        "balanced_kernel": check_balanced_kernel(),
        "arbitrary_subspace_cover": check_arbitrary_subspace_cover(),
        "subcube_circuits": check_subcube_circuits(),
    }
    rendered = json.dumps(report, indent=2, sort_keys=True)
    if arguments.json:
        arguments.json.write_text(rendered + "\n", encoding="utf-8")
    print(rendered)


if __name__ == "__main__":
    main()

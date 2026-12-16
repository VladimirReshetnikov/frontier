"""Modest exhaustive checks of structured completion-count semantics.

This tests explicit finite enumeration and exact moment reconstruction.  It
does not implement or test the asymptotic transfer-factorization theorem.
"""

from collections import Counter
from itertools import combinations, product
from random import Random
from time import perf_counter

from moments import restricted_count, support_residual
from structured import (
    connected_fibers, connected_profile, determinant_bareiss,
    induced_connected, matching_fibers, matching_profile,
    symmetric_toeplitz_graph, toeplitz_matrix, tree_count_enumerate,
)


def permanent_subset_dp(matrix, rows, columns):
    """Independent permanent check using subsets, not permutations."""
    states = {0: 1}
    for i in rows:
        following = {}
        for mask, multiplicity in states.items():
            for index, j in enumerate(columns):
                bit = 1 << index
                if not mask & bit and matrix[i][j]:
                    following[mask | bit] = following.get(mask | bit, 0) + multiplicity
        states = following
    return states.get((1 << len(columns)) - 1, 0)


def assert_profile(profile):
    positive_histogram = Counter(value for value in profile.fibers.values() if value)
    assert profile.histogram() == dict(positive_histogram)
    assert profile.count == sum(positive_histogram.values())
    assert profile.indicator.distinct == len(positive_histogram)
    assert support_residual(profile.indicator.coefficients, profile.moment) == 0


def check_prefixes(profile, n, restricted_oracle, direct_positive):
    checks = 0
    for prefix in product((0, 1), repeat=min(2, n)):
        fibers = restricted_oracle(prefix)
        oracle = lambda t: sum(value ** t for value in fibers.values())
        answer = restricted_count(profile.indicator.coefficients, oracle)
        assert answer == sum(direct_positive(item) for item in fibers)
        # Check that restricting the boundary only discards visible items.
        assert all(profile.fibers[item] == value for item, value in fibers.items())
        checks += 1
    return checks


def run():
    started = perf_counter()
    rng = Random(20261213)
    matrix_instances = matching_instances = permanent_checks = matching_prefixes = 0
    maximum_matching_diversity = 0

    # Every binary Toeplitz matrix through order three, with every row set.
    matrix_cases = []
    for n in range(1, 4):
        for diagonal in product((0, 1), repeat=2 * n - 1):
            rows = [row_set for k in range(n + 1)
                    for row_set in combinations(range(n), k)]
            matrix_cases.append((toeplitz_matrix(n, diagonal), rows))

    # Reproducible arbitrary order-four/five examples, plus extremal patterns.
    for n in (4, 5):
        diagonals = [tuple(rng.randrange(2) for _ in range(2 * n - 1))
                     for _ in range(32)]
        diagonals += [(0,) * (2 * n - 1), (1,) * (2 * n - 1),
                      tuple(int(i == n - 1) for i in range(2 * n - 1))]
        for diagonal in diagonals:
            rows = [tuple(sorted(rng.sample(range(n), k))) for k in range(n + 1)]
            matrix_cases.append((toeplitz_matrix(n, diagonal), rows))

    for matrix, row_sets in matrix_cases:
        matrix_instances += 1
        n = len(matrix)
        for rows in row_sets:
            profile = matching_profile(matrix, rows)
            assert_profile(profile)
            maximum_matching_diversity = max(maximum_matching_diversity,
                                             profile.indicator.distinct)
            for columns, value in profile.fibers.items():
                assert value == permanent_subset_dp(matrix, rows, columns)
                permanent_checks += 1
            matching_prefixes += check_prefixes(
                profile, n, lambda prefix: matching_fibers(matrix, rows, prefix),
                lambda columns: permanent_subset_dp(matrix, rows, columns) > 0)
            matching_instances += 1

    graph_instances = connected_instances = tree_checks = connected_prefixes = 0
    nonempty_tree_checks = maximum_tree_diversity = 0
    for n in range(1, 6):
        for bits in product((0, 1), repeat=n - 1):
            distances = [i + 1 for i, bit in enumerate(bits) if bit]
            matrix = symmetric_toeplitz_graph(n, distances)
            graph_instances += 1
            for k in range(n + 1):
                profile = connected_profile(matrix, k)
                assert_profile(profile)
                maximum_tree_diversity = max(maximum_tree_diversity,
                                             profile.indicator.distinct)
                for vertices, value in profile.fibers.items():
                    assert value == tree_count_enumerate(matrix, vertices)
                    assert (value > 0) == induced_connected(matrix, vertices)
                    tree_checks += 1
                    nonempty_tree_checks += bool(vertices)
                assert profile.count == sum(induced_connected(matrix, vertices)
                                            for vertices in profile.fibers)
                connected_prefixes += check_prefixes(
                    profile, n, lambda prefix: connected_fibers(matrix, k, prefix),
                    lambda vertices: induced_connected(matrix, vertices))
                connected_instances += 1

    # Exercise determinant conventions, singularity, and a required row swap.
    determinant_cases = [([], 1), ([[7]], 7), ([[0, 2], [3, 4]], -6),
                         ([[1, 2], [2, 4]], 0),
                         ([[0, 2, 1], [3, 4, 5], [6, 7, 8]], 9)]
    for matrix, expected in determinant_cases:
        assert determinant_bareiss(matrix) == expected

    elapsed = perf_counter() - started
    print("Structured completion-spectrum reference checks: PASS")
    print(f"Binary Toeplitz matrix instances: {matrix_instances}")
    print(f"Matching profiles (fixed row set): {matching_instances}")
    print(f"Permanent values checked against independent subset DP: {permanent_checks}")
    print(f"Matching prefix restrictions using the global indicator: {matching_prefixes}")
    print(f"Maximum positive permanent-level diversity observed: {maximum_matching_diversity}")
    print(f"Symmetric Toeplitz graphs, all orders 1 through 5: {graph_instances}")
    print(f"Connected-set profiles, all cardinalities including zero: {connected_instances}")
    print(f"Induced-set tree counts checked against edge enumeration: {tree_checks}")
    print(f"Nonempty Laplacian-cofactor cases: {nonempty_tree_checks}")
    print(f"Empty-set cases assigned value zero: {tree_checks - nonempty_tree_checks}")
    print(f"Nonempty induced sets independently checked by BFS: {nonempty_tree_checks}")
    print(f"Connectivity prefix restrictions using the global indicator: {connected_prefixes}")
    print(f"Maximum positive spanning-tree-level diversity observed: {maximum_tree_diversity}")
    print(f"Additional Bareiss determinant cases: {len(determinant_cases)}")
    print(f"Elapsed seconds: {elapsed:.3f}")
    print("All arithmetic is exact; these checks do not implement the fast counting theorem.")


if __name__ == "__main__":
    run()

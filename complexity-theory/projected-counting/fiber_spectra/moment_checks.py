"""Independent finite checks for moments.py (standard library only).

Explicit histograms here supply an oracle for checks.  The reconstruction
module itself never receives these histograms and never enumerates a relation.
"""

from fractions import Fraction
from math import comb
from random import Random

from moments import (
    SpectrumBoundExceeded,
    count_filtered,
    evaluate,
    interpolation_coefficients,
    joint_histogram,
    positive_integer_roots,
    projector_coefficients,
    reconstruct,
    recover_histogram,
    total_variation,
)


def assert_raises(exception, callback):
    try:
        callback()
    except exception:
        return
    raise AssertionError(f"Expected {exception.__name__}")


def oracle(histogram):
    calls = []

    def moment(j):
        calls.append(j)
        return sum(count * a ** j for a, count in histogram.items())

    return moment, calls


def check_histogram(histogram, zeros=0, upper_bound=None):
    moment, calls = oracle(histogram)
    result = reconstruct(moment)
    assert result.degree == len(histogram)
    assert result.image_size == sum(histogram.values())
    expected_calls = 1 if not histogram else 2 * len(histogram) + 1
    assert calls == list(range(1, expected_calls + 1))
    assert result.residual == 0
    p = projector_coefficients(result)
    assert evaluate(p, 0) == 0
    assert all(evaluate(p, a) == 1 for a in histogram)
    recovered = recover_histogram(
        result, domain_size=zeros + sum(histogram.values()), upper_bound=upper_bound
    )
    assert recovered == {0: zeros, **histogram}
    if histogram:
        full_residual = sum(
            result.annihilator[i] * result.annihilator[j]
            * result.moment(i + j + 1)
            for i in range(result.degree + 1)
            for j in range(result.degree + 1)
        )
        assert full_residual == 0
    # Delete some visible points, preserving every retained point's fiber.
    filtered = {a: count // 2 for a, count in histogram.items()}
    callback, filter_calls = oracle(filtered)
    assert count_filtered(result, callback) == sum(filtered.values())
    assert filter_calls == list(range(1, result.degree + 1))


def run():
    rng = Random(1618033)
    checked = 0
    for t in range(7):
        for _ in range(15):
            nodes = sorted(rng.sample(range(1, 81), t))
            histogram = {a: rng.randrange(1, 25) for a in nodes}
            check_histogram(histogram, zeros=rng.randrange(20), upper_bound=80)
            checked += 1
    huge = {2 ** 100 + 3: 5, 2 ** 100 + 37: 11, 2 ** 101 - 1: 7}
    check_histogram(huge, zeros=17, upper_bound=2 ** 101)
    check_histogram({2: 3, 7: 5}, upper_bound=None)
    print(f"Reconstruction, projector, root isolation and filtered counts: {checked + 2} histograms")

    source = {
        (0, 0): 2, (0, 1): 0, (0, 5): 1,
        (2, 0): 3, (2, 1): 4, (2, 5): 0,
        (7, 0): 0, (7, 1): 2, (7, 5): 6,
    }
    left = reconstruct(lambda j: sum(c * a ** j for (a, b), c in source.items()))
    right = reconstruct(lambda j: sum(c * b ** j for (a, b), c in source.items()))
    calls = []

    def mixed(i, j):
        calls.append((i, j))
        return sum(c * a ** i * b ** j for (a, b), c in source.items())

    result = joint_histogram(left, right, mixed, domain_size=sum(source.values()))
    assert result == source
    assert calls == [(1, 1), (1, 2), (2, 1), (2, 2)]
    z_left = sum(c * a for (a, b), c in source.items())
    z_right = sum(c * b for (a, b), c in source.items())
    tv = total_variation(result, z_left, z_right)
    direct = sum(c * abs(Fraction(a, z_left) - Fraction(b, z_right))
                 for (a, b), c in source.items()) / 2
    assert tv == direct
    # Empty marginal and all-zero pair cases exercise 1x1 Vandermonde factors.
    empty = reconstruct(lambda j: 0)
    assert joint_histogram(empty, empty, lambda i, j: 0, domain_size=9) == {(0, 0): 9}
    one = reconstruct(lambda j: 4 * 3 ** j)
    assert joint_histogram(empty, one, lambda i, j: 0, domain_size=7) == {(0, 0): 3, (0, 3): 4}
    print(f"Joint histogram and exact total variation: TV = {tv}; empty marginals checked")

    nodes = [0, 2, 7, 19]
    for target in nodes:
        p = interpolation_coefficients(nodes, [int(a == target) for a in nodes])
        assert [evaluate(p, a) for a in nodes] == [int(a == target) for a in nodes]
    print("Lagrange indicator interpolation: four nodes checked")

    for t in range(1, 8):
        for known in (True, False):
            m = 2 * t if known else 2 * t + 1
            even = {i: comb(m, i) for i in range(2, m + 1, 2)}
            odd = {i: comb(m, i) for i in range(1, m + 1, 2)}
            assert len(even) == t
            assert len(odd) == t if known else len(odd) == t + 1
            assert sum(even.values()) + 1 == sum(odd.values())
            for j in range(1, m):
                assert sum(c * a ** j for a, c in even.items()) == sum(c * a ** j for a, c in odd.items())
            # At order m the alternating finite difference is nonzero.
            assert sum(c * a ** m for a, c in even.items()) != sum(c * a ** m for a, c in odd.items())
    print("Sharp prefix-moment ambiguity identities: t = 1,...,7, both regimes")

    assert_raises(SpectrumBoundExceeded, lambda: reconstruct(lambda j: 2 ** j + 3 ** j, max_degree=1))
    assert_raises(ValueError, lambda: reconstruct(lambda j: -1))
    assert_raises(ValueError, lambda: reconstruct(lambda j: 2 ** (j - 1)))
    assert_raises(ValueError, lambda: positive_integer_roots([Fraction(-1, 2), 1]))
    assert_raises(ValueError, lambda: positive_integer_roots([4, -4, 1]))
    assert_raises(ValueError, lambda: positive_integer_roots([-7, 1], upper_bound=6))
    assert_raises(ValueError, lambda: positive_integer_roots([1, 0, 1]))
    print("Malformed data, insufficient caps and invalid roots: seven rejection checks")


if __name__ == "__main__":
    run()

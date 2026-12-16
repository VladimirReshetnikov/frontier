"""Deterministic checks for integer spectrum recovery and level filters.

The finite oracles are exact histogram sums, not a fast #SAT implementation.
Huge root values test binary interval isolation; they are never enumerated.
"""

from fractions import Fraction
from random import Random

from moments import evaluate, histogram_moment, positive_indicator
from spectrum import (
    annihilator_from_indicator,
    count_filtered,
    exact_level_filter,
    integer_roots,
    recover_spectrum,
    selected_level_filter,
    sign_variations,
    sturm_sequence,
)


def expect_error(exception, function, *args, **kwargs):
    try:
        function(*args, **kwargs)
    except exception:
        return
    raise AssertionError(f"{function.__name__} did not raise {exception.__name__}")


def polynomial_from_roots(roots):
    result = [1]
    for a in roots:
        new = [0] * (len(result) + 1)
        for i, c in enumerate(result):
            new[i] -= a * c
            new[i + 1] += c
        result = new
    return tuple(Fraction(c) for c in result)


def check_histogram(histogram, hidden_bits, rng):
    oracle = histogram_moment(histogram)
    indicator = positive_indicator(oracle)
    spectrum = recover_spectrum(indicator, hidden_bits)
    assert spectrum.histogram() == dict(sorted(histogram.items()))
    assert spectrum.annihilator == polynomial_from_roots(sorted(histogram))
    assert annihilator_from_indicator(indicator) == spectrum.annihilator
    d = len(histogram)
    if d:
        assert spectrum.isolation.occupied_intervals <= d * (hidden_bits + 1)
        assert spectrum.isolation.sturm_evaluations <= 2 + d * hidden_bits
        assert spectrum.isolation.maximum_depth <= hidden_bits
    else:
        assert spectrum.isolation.occupied_intervals == 0
    positive_filter = selected_level_filter(spectrum, histogram)
    assert positive_filter == indicator.coefficients
    for a in histogram:
        assert evaluate(positive_filter, a) == 1
    assert evaluate(positive_filter, 0) == 0
    assert count_filtered(positive_filter, oracle) == sum(histogram.values())

    universe = 1 << (sum(histogram.values()) + 1).bit_length()
    for target in (0, 1, 1 << hidden_bits, (1 << hidden_bits) + 1, *histogram):
        coefficients = exact_level_filter(spectrum, target)
        expected = histogram.get(target, 0) if target else universe - sum(histogram.values())
        assert count_filtered(coefficients, oracle, universe) == expected
        for node in (0, *histogram):
            assert evaluate(coefficients, node) == int(node == target)

    # Reuse a global filter after discarding arbitrary visible points. This
    # models prefix restrictions without reconstructing the spectrum again.
    restricted = {a: rng.randrange(h + 1) for a, h in histogram.items()}
    restricted = {a: h for a, h in restricted.items() if h}
    restricted_oracle = histogram_moment(restricted)
    restricted_universe = 1 << (sum(restricted.values()) + 1).bit_length()
    selected = [a for a in histogram if rng.randrange(2)]
    if rng.randrange(2):
        selected.append(0)
    coefficients = selected_level_filter(spectrum, selected)
    expected = sum(restricted.get(a, 0) for a in selected if a)
    if 0 in selected:
        expected += restricted_universe - sum(restricted.values())
    assert count_filtered(coefficients, restricted_oracle, restricted_universe) == expected
    return spectrum.isolation


def main():
    rng = Random(20261213)
    cases = [{}, {1: 1}, {1: 19}, {1: 3, 2: 7}, {1: 4, 4: 9, 8: 6}]
    for _ in range(90):
        m = rng.randrange(1, 8)
        d = rng.randrange(1, min(7, 1 << m) + 1)
        nodes = sorted(rng.sample(range(1, (1 << m) + 1), d))
        cases.append({a: rng.randrange(1, 50) for a in nodes})
    for histogram in cases:
        m = (max(histogram, default=1) - 1).bit_length()
        check_histogram(histogram, m, rng)
    print(f"PASS: {len(cases)} finite integer histograms, all frequencies recovered exactly.")

    huge_cases = [
        {1: 3, 1 << 200: 5},
        {(1 << 200) - 2: 17, (1 << 200) - 1: 23, 1 << 200: 41},
        {1: 11, 2: 13, 1 << 199: 19, (1 << 200) - 1: 29, 1 << 200: 37},
    ]
    for d in range(1, 7):
        for _ in range(3):
            nodes = set()
            while len(nodes) < d:
                nodes.add(1 + rng.getrandbits(200))
            huge_cases.append({a: 1 + rng.getrandbits(30) for a in nodes})
    stats = [check_histogram(histogram, 200, rng) for histogram in huge_cases]
    print(f"PASS: {len(huge_cases)} histograms with roots up to 2^200; no root-value scan.")
    print("PASS: every isolation obeyed occupied_intervals <= D*(m+1), "
          "Sturm_evaluations <= 2+D*m, and maximum_depth <= m.")
    print(f"Largest occupied-interval count in the 200-bit suite: "
          f"{max(s.occupied_intervals for s in stats)}.")

    # This chain ends in -1. Replacing it by +1 would corrupt root counts.
    chain = sturm_sequence((1, 0, 1))  # x^2+1
    assert chain[-1] == (-1,)
    assert sign_variations(chain, -10) - sign_variations(chain, 10) == 0
    expect_error(ValueError, integer_roots, (1, -2, 1), 4)  # repeated root
    expect_error(ValueError, integer_roots, (-3, 2), 4)  # half-integer root
    expect_error(ValueError, integer_roots, (-2, 3), 4)  # noninteger root
    expect_error(ValueError, integer_roots, (-9, 1), 8)  # outside bound
    expect_error(ValueError, integer_roots, (1, 0, 1), 8)  # nonreal roots
    expect_error(ValueError, count_filtered, (1,), lambda t: 0)
    expect_error(TypeError, integer_roots, (0.5, 1), 4)
    print("PASS: signed Sturm normalization and invalid spectrum inputs checked.")

    # Linear-size circuit f(b,u,v)=(b,u,(1-b)v), with p=7 and r=200.
    p, r = 7, 200
    histogram = {1: 1 << (p + r), 1 << r: 1 << p}
    oracle = lambda t: (1 << (p + r)) + (1 << (p + r * t))
    spectrum = recover_spectrum(positive_indicator(oracle), r)
    assert spectrum.histogram() == histogram
    assert sum(spectrum.multiplicities) == (1 << (p + r)) + (1 << p)
    assert count_filtered(exact_level_filter(spectrum, 1 << r), oracle) == 1 << p
    print("PASS: two-level circuit image example with maximum fiber 2^200.")

    # Universal truth is the top completion level, including m=0.
    for m in range(0, 8):
        histogram = {1 << m: 3}
        if m:
            histogram[1] = 11
        oracle = histogram_moment(histogram)
        spectrum = recover_spectrum(positive_indicator(oracle), m)
        assert count_filtered(exact_level_filter(spectrum, 1 << m), oracle) == 3
    print("PASS: universal, unique-completion, selected-level, zero-level, "
          "and restricted-profile filters.")
    print("All checks use exact integers/rationals and finite moment oracles. "
          "They validate the reduction, not the external fast counting algorithm.")


if __name__ == "__main__":
    main()

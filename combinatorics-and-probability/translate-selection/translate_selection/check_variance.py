#!/usr/bin/env python3
"""Exact finite checks for uncovered points of translates in a prime cyclic group.

Run with Python 3.10+ and no third-party packages. All moments, probabilities,
and comparisons of extremizers use fractions or integers. Only the optional
comparison with the exponential lower-tail bound uses floating point.
"""

from fractions import Fraction
from itertools import combinations
from math import comb, exp


def mask(elements):
    return sum(1 << j for j in elements)


def translates(bits, p):
    """Rotate the p-bit encoding of a subset through all additive shifts."""
    full = (1 << p) - 1
    return tuple(((bits << h) | (bits >> (p - h))) & full for h in range(p))


def progression_masks(p, t):
    return {
        mask((a + h * i) % p for i in range(t))
        for h in range(1, p)
        for a in range(p)
    }


def interval_overlaps(p, t):
    """Overlap sizes for [0,t-1] modulo p, including wraparound."""
    return [max(0, t - h) + max(0, t - (p - h)) for h in range(p)]


def overlap_variance(p, t, q, overlaps):
    mean = p * q**t
    second_moment = p * sum(q ** (2 * t - k) for k in overlaps)
    return second_moment - mean**2


def direct_law(p, offsets, q):
    """Enumerate each Bernoulli sample from scratch and count surviving copies.

    A point x is missed exactly when x-T is contained in the uncovered sample.
    The list of tested patterns is built from subtraction modulo p here,
    independently of the circular bit rotation used by the covariance check.
    """
    patterns = [mask((x - s) % p for s in offsets) for x in range(p)]
    hit = q.numerator
    miss = q.denominator - hit
    weight = [hit**size * miss ** (p - size) for size in range(p + 1)]
    counts = [0] * (p + 1)
    for sample in range(1 << p):
        count = sum((sample & pattern) == pattern for pattern in patterns)
        counts[count] += weight[sample.bit_count()]
    scale = q.denominator**p
    assert sum(counts) == scale
    mean = Fraction(sum(k * w for k, w in enumerate(counts)), scale)
    second = Fraction(sum(k * k * w for k, w in enumerate(counts)), scale)
    half_mean_tail = Fraction(
        sum(w for k, w in enumerate(counts) if 2 * k <= mean), scale
    )
    return mean, second - mean**2, half_mean_tail


def check(p, q, direct_sizes):
    tested = direct_count = classified_sizes = 0
    example = None
    for t in range(1, p):
        interval = interval_overlaps(p, t)
        maximum = overlap_variance(p, t, q, interval)
        mean = p * q**t
        progressions = progression_masks(p, t)
        maximizing_sets = set()
        if 2 * t - 1 <= p:
            closed_form = mean * (
                1 + 2 * sum(q**j for j in range(1, t)) - (2 * t - 1) * q**t
            )
            assert maximum == closed_form
        for offsets in combinations(range(p), t):
            bits = mask(offsets)
            overlaps = [(bits & shifted).bit_count() for shifted in translates(bits, p)]
            for k in range(t + 1):
                # The interval realizes every extremal hinge sum in Pollard's bound.
                assert sum(max(v - k, 0) for v in overlaps) <= sum(
                    max(v - k, 0) for v in interval
                )
            variance = overlap_variance(p, t, q, overlaps)
            assert variance <= maximum
            if variance == maximum:
                maximizing_sets.add(bits)
            elif 2 * t - 1 <= p and t >= 3:
                runs = min(t - k for k in overlaps[1:])
                run_gap = mean * (1 - q)**2 * sum(
                    u * (u - 1) * q ** (u - 1) for u in range(2, runs + 1)
                )
                assert maximum - variance >= run_gap >= 2 * mean * q * (1 - q)**2
                if t == 3:
                    assert maximum - variance == run_gap
            tested += 1
            # Ordered dependency sum, diagonal included, divided by the mean.
            delta_ratio = sum(q ** (t - v) for v in overlaps if v > 0)
            if 2 * t - 1 <= p:
                bound = (1 + q) / (1 - q) + (t - 1)**2 * q**t
                assert delta_ratio <= bound
            if t in direct_sizes:
                direct_mean, direct_variance, probability = direct_law(p, offsets, q)
                assert direct_mean == mean and direct_variance == variance
                # One representative lower tail, at half the mean.
                assert float(probability) <= exp(-float(mean / (8 * delta_ratio))) + 1e-14
                direct_count += 1
            if p == 11 and t == 3 and offsets == (0, 1, 3):
                example = (variance, maximum, len(progressions), comb(p, t))
        assert maximizing_sets == progressions
        classified_sizes += 1
    print(
        f"p={p:2d}  q={q}  offset sets={tested:5d}  sizes classified={classified_sizes:2d}"
        f"  full Bernoulli laws={direct_count:3d}  configurations/law={1 << p if direct_count else 0}"
    )
    return example


def main():
    print("Exact checks on nonempty proper subsets T of the prime field")
    print("q = probability a single site lies outside the random covering set")
    example = None
    checks = [
        (3, Fraction(1, 2), range(1, 3)),
        (5, Fraction(1, 3), range(1, 5)),
        (7, Fraction(1, 2), range(1, 7)),
        (7, Fraction(2, 3), range(1, 7)),
        (11, Fraction(1, 2), {3}),
        (13, Fraction(2, 3), set()),
    ]
    for p, q, sizes in checks:
        result = check(p, q, sizes)
        if result is not None:
            example = result
    nonap, ap, ap_count, total = example
    print()
    print(f"p=11, q=1/2, |T|=3: variance for T={{0,1,3}} = {nonap}.")
    print(f"Maximum variance = {ap}, attained by exactly {ap_count} of the {total} sets.")
    print(f"Deficit = {ap - nonap}, attaining the sharp uniform nonprogression gap.")
    print("All maximizing sets are exactly the arithmetic progressions, for every tested p, q and t.")
    print("All hinge comparisons, exact moment identities and tested lower-tail bounds passed.")


if __name__ == "__main__":
    main()

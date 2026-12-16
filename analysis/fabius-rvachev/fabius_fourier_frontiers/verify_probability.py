#!/usr/bin/env python3
"""Exact finite checks for the binary-run proofs.

These checks validate identities and boundary conventions used in the proofs.
They are not numerical proofs of a limiting probability theorem.
All checks use Python integer arithmetic or fractions.Fraction.
"""

from fractions import Fraction
from itertools import product
from random import Random


def reward(length):
    return length * (length - 3) // 2


def observed_reward(observed, length):
    return observed * length - observed * (observed - 1) // 2


def horizon(total_length, observed_limit):
    if total_length <= observed_limit:
        return Fraction(total_length * total_length, 2)
    return observed_limit * total_length - Fraction(observed_limit**2, 2)


def parse_runs(bits, observed_limit):
    """Return (full length, observed length) for one-sided observed runs."""
    runs = []
    start = 0
    while start < observed_limit:
        end = start + 1
        while end < len(bits) and bits[end] == bits[start]:
            end += 1
        assert end < len(bits), "Need a terminating opposite digit."
        runs.append((end - start, min(end, observed_limit) - start))
        start = end
    return runs


def main():
    partial_checks = 0
    for length in range(1, 151):
        for observed in range(length + 1):
            residual = length - observed
            centered = observed_reward(observed, length) - 2 * observed
            difference = centered - reward(length)
            assert difference == residual * (3 - residual) // 2
            assert difference <= 1
            partial_checks += 1
    print(f"Exact incomplete-run identity: {partial_checks} cases passed.")

    moment_checks = 0
    partial = Fraction(0)
    for cutoff in range(1, 81):
        partial += Fraction(reward(cutoff), 2**cutoff)
        # The omitted geometric tail is exactly N(N+1)/2^(N+1).
        tail = Fraction(cutoff * (cutoff + 1), 2 ** (cutoff + 1))
        assert partial + tail == 0
        moment_checks += 1
    print(f"Exact centering of quadratic geometric reward: {moment_checks} cutoffs passed.")

    binary_checks = 0
    for n in range(1, 13):
        for word in product((0, 1), repeat=n):
            for extension in range(6):
                # Extend the last run past the horizon, then terminate it.
                bits = list(word) + [word[-1]] * extension + [1 - word[-1], word[-1]]
                runs = parse_runs(bits, n)
                direct = 0
                for j in range(n):
                    end = j + 1
                    while bits[end] == bits[j]:
                        end += 1
                    direct += end - j
                via_runs = sum(observed_reward(m, length) for length, m in runs)
                assert direct == via_runs
                partial_sums = []
                running = 0
                for length, _ in runs:
                    running += reward(length)
                    partial_sums.append(running)
                assert direct - 2 * n <= 1 + max(partial_sums)

                for threshold in (1, 2, 3, max(1, n // 2)):
                    long_runs = [(length, m) for length, m in runs if length >= threshold]
                    total_length = sum(length for length, _ in long_runs)
                    observed = sum(m for _, m in long_runs)
                    long_reward = sum(observed_reward(m, length) for length, m in long_runs)
                    merge_bound = observed * total_length - Fraction(observed**2, 2) + Fraction(observed, 2)
                    assert long_reward <= merge_bound
                    assert merge_bound <= horizon(total_length, n) + Fraction(n, 2)
                    assert direct <= n * threshold + Fraction(n, 2) + horizon(total_length, n)
                binary_checks += 1
    print(f"Exact binary-word and stopped/horizon bounds: {binary_checks} cases passed.")

    rng = Random(20261214)
    geometry_checks = 0
    for _ in range(10000):
        count = rng.randrange(1, 12)
        lengths = [rng.randrange(1, 201) for _ in range(count)]
        observed = [rng.randrange(length + 1) for length in lengths]
        total = sum(lengths)
        used = sum(observed)
        left = sum(Fraction(m * length) - Fraction(m * m, 2) for m, length in zip(observed, lengths))
        right = used * total - Fraction(used * used, 2)
        difference = sum(observed[i] * lengths[j] + observed[j] * lengths[i] - observed[i] * observed[j]
                         for i in range(count) for j in range(i + 1, count))
        assert right - left == difference
        assert difference >= 0
        geometry_checks += 1
    print(f"Exact merging identity for arbitrary observed run lengths: {geometry_checks} cases passed.")
    print("All checks passed. Limiting probability statements are proved analytically in the paper.")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Exact finite checks for the marked-partition bounds. Standard library only."""
from math import comb, prod
import json


def partitions(n):
    """Canonical restricted-growth construction of all set partitions."""
    if n == 0:
        yield []
        return
    for blocks in partitions(n - 1):
        yield blocks + [[n]]
        for i in range(len(blocks)):
            yield blocks[:i] + [blocks[i] + [n]] + blocks[i + 1:]


def main():
    max_n = 80
    stirling = [[0] * (max_n + 1) for _ in range(max_n + 1)]
    stirling[0][0] = 1
    bounds = refined = 0
    for n in range(1, max_n + 1):
        for k in range(1, n + 1):
            stirling[n][k] = k * stirling[n - 1][k] + stirling[n - 1][k - 1]
            count = stirling[n][k]
            total = comb(n, k) * k ** (n - k)
            q, r = divmod(n, k)
            maximum = q ** (k - r) * (q + 1) ** r
            assert maximum * count >= total >= (n - k + 1) * count
            if k > 1 and n - k > 1:
                assert maximum * count > total > (n - k + 1) * count
            else:
                assert maximum * count == total == (n - k + 1) * count
            bounds += 1
            if 2 <= k <= n - 2:
                s = n - k
                exceptional = comb(n, s + 1)
                improved_numerator = total + (s - 1) * exceptional
                assert 2 * s * count <= improved_numerator
                assert (s + 1) * improved_numerator <= 2 * s * total
                if s == 2:
                    assert 2 * s * count == improved_numerator
                refined += 1

    enumerated = weighted_cases = 0
    for n in range(1, 10):
        totals = [0] * (n + 1)
        counts = [0] * (n + 1)
        for blocks in partitions(n):
            k = len(blocks)
            totals[k] += prod(map(len, blocks))
            counts[k] += 1
            enumerated += 1
        for k in range(1, n + 1):
            assert counts[k] == stirling[n][k]
            assert totals[k] == comb(n, k) * k ** (n - k)
            weighted_cases += 1
    result = {
        'all_passed': True,
        'stirling_sandwich_cases': bounds,
        'refined_bound_cases': refined,
        'bounds_max_n': max_n,
        'set_partitions_enumerated': enumerated,
        'marked_identity_cases': weighted_cases,
        'enumeration_max_n': 9,
    }
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()

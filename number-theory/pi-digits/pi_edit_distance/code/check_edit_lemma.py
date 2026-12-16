#!/usr/bin/env python3
"""Exact finite checks for vocabulary transport under edit distance.

The mathematical proof is independent of these finite enumerations.
All computations use Python integers and exhaustive binary word lists.
"""
import argparse
import itertools
import json
import time
from pathlib import Path


def words_up_to(n):
    return [''.join(w) for k in range(n + 1)
            for w in itertools.product('01', repeat=k)]


def vocabulary(w, k):
    return len({w[i:i + k] for i in range(len(w) - k + 1)})


def edit_distance(x, y):
    row = list(range(len(y) + 1))
    for i, a in enumerate(x, 1):
        new = [i]
        for j, b in enumerate(y, 1):
            new.append(min(new[-1] + 1, row[j] + 1,
                           row[j - 1] + (a != b)))
        row = new
    return row[-1]


def interval_data(x):
    # Entries grouped by right endpoint: (left endpoint, k, vocabulary).
    out = [[] for _ in range(len(x) + 1)]
    for right in range(1, len(x) + 1):
        for left in range(right):
            z = x[left:right]
            for k in range(1, len(z) + 1):
                out[right].append((left, k, vocabulary(z, k)))
    return out


def ceil_positive(n, d):
    return max(0, (n + d - 1) // d)


def verify_transport(words, maxlen):
    profiles = {w: [0] + [vocabulary(w, k) for k in range(1, maxlen + 1)]
                for w in words}
    local_checks = 0
    family_checks = 0
    no_repeat_checks = 0
    maximum_bound = 0
    witness = None
    for x in words:
        data = interval_data(x)
        for y in words:
            distance = edit_distance(x, y)
            p = profiles[y]
            best = [0] * (len(x) + 1)
            for right in range(1, len(x) + 1):
                best[right] = best[right - 1]
                for left, k, v in data[right]:
                    bound = ceil_positive(v - p[k], k)
                    assert bound <= distance, (x, y, left, right, k, bound, distance)
                    local_checks += 1
                    if v == right - left - k + 1:
                        simplified = ceil_positive(right - left - k + 1 - p[k], k)
                        assert simplified == bound
                        no_repeat_checks += 1
                    best[right] = max(best[right], best[left] + bound)
            # This DP optimizes over ALL collections of disjoint source
            # intervals and an independent factor length for each interval.
            assert best[-1] <= distance, (x, y, best[-1], distance)
            family_checks += 1
            if best[-1] > maximum_bound:
                maximum_bound = best[-1]
                witness = {'source': x, 'target': y,
                           'certificate': best[-1], 'distance': distance}
    return {'word_pairs': family_checks, 'single_interval_checks': local_checks,
            'optimized_disjoint_interval_checks': family_checks,
            'no_repeat_specialization_checks': no_repeat_checks,
            'largest_certificate': witness}


def in_model(w, c, k0):
    return all(vocabulary(w, k) <= c * k for k in range(k0, len(w) + 1))


def fewest_pieces(y, c, k0):
    if not y:
        return 1  # One empty comparison piece is allowed.
    n = len(y)
    dp = [0] + [n + 1] * n
    for right in range(1, n + 1):
        dp[right] = min(dp[left] + 1 for left in range(right)
                        if in_model(y[left:right], c, k0))
    return dp[-1]


def forbidden_packing(x, c, k0):
    n = len(x)
    dp = [0] * (n + 1)
    for right in range(1, n + 1):
        dp[right] = dp[right - 1]
        for left in range(right):
            z = x[left:right]
            if any(vocabulary(z, k) > c * k for k in range(k0, len(z) + 1)):
                dp[right] = max(dp[right], dp[left] + 1)
    return dp[-1]


def verify_piecewise(words):
    results = []
    for c, k0 in ((1, 1), (1, 2)):
        pieces = {y: fewest_pieces(y, c, k0) for y in words}
        pack = {x: forbidden_packing(x, c, k0) for x in words}
        checks = 0
        for x in words:
            for y in words:
                distance = edit_distance(x, y)
                assert pack[x] <= distance + pieces[y] - 1, (
                    x, y, pack[x], distance, pieces[y], c, k0)
                checks += 1
        # A witness showing why joins must be charged at all.
        results.append({'C': c, 'k0': k0, 'word_pairs': checks,
                        'maximum_disjoint_forbidden_cells': max(pack.values()),
                        'maximum_required_model_pieces': max(pieces.values())})
    return results


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--max-length', type=int, default=7)
    parser.add_argument('--piecewise-length', type=int, default=8)
    parser.add_argument('--output', type=Path,
                        default=Path(__file__).with_name('edit_lemma_checks.json'))
    args = parser.parse_args()
    start = time.monotonic()
    result = {
        'status': 'passed',
        'alphabet': 'binary',
        'arithmetic': 'exact Python integers',
        'scope_note': 'Finite enumerations supplement the separate mathematical proof.',
        'transport_max_length': args.max_length,
        'transport': verify_transport(words_up_to(args.max_length), args.max_length),
        'piecewise_max_length': args.piecewise_length,
        'piecewise': verify_piecewise(words_up_to(args.piecewise_length)),
    }
    result['elapsed_seconds'] = round(time.monotonic() - start, 3)
    args.output.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()

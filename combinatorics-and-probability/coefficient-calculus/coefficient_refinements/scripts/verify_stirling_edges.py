#!/usr/bin/env python3
"""Exact cross-checks for the prime-adic Stirling edge calculus.

Uses only Python's standard library.  The mathematical proofs are in the
paper; this independent recurrence check guards against normalization and
indexing mistakes.  Run: python verify_stirling_edges.py [--max-n 250].
"""

from argparse import ArgumentParser
from math import comb, factorial
import json


def first_kind_rows(limit):
    rows = [[1]]
    for n in range(1, limit + 1):
        row = [0] * (n + 1)
        for k, value in enumerate(rows[-1]):
            row[k] += (n - 1) * value
            row[k + 1] += value
        rows.append(row)
    return rows


def valuation(value, prime):
    assert value > 0
    result = 0
    while value % prime == 0:
        result += 1
        value //= prime
    return result


def quotients(number, prime):
    result = [number]
    while result[-1]:
        result.append(result[-1] // prime)
    result.append(0)
    return result


def lower_bound(number, index, prime):
    return sum(max(q - index, 0) for q in quotients(number, prime)[1:])


def digit_product(number, prime):
    result = 1
    while number:
        result *= number % prime + 1
        number //= prime
    return result


def edge_residue(number, index, prime, scale, small_rows):
    q = quotients(number, prime)
    assert 0 <= scale < len(q) - 1
    assert q[scale + 1] <= index <= q[scale]
    Q = q[scale + 1]
    digit = q[scale] - prime * Q
    D = sum(q[1:scale + 1])
    unit = (-1) ** D
    for r in range(scale):
        unit *= factorial(q[r] - prime * q[r + 1])
    # Expansion of y^Q (y^(p-1)-1)^Q prod_{j=1}^digit(y+j).
    residual = 0
    for j in range(digit + 1):
        difference = index - Q - j
        if difference >= 0 and difference % (prime - 1) == 0:
            t = difference // (prime - 1)
            if t <= Q:
                residual += (small_rows[digit + 1][j + 1]
                             * comb(Q, t) * (-1) ** (Q - t))
    return (unit * residual) % prime


def contact_count(number, prime, small_rows):
    result = 1
    while number:
        Q, digit = divmod(number, prime)
        if digit == prime - 1:
            edge_count = digit_product(Q + 1, prime)
        else:
            small_count = sum(value % prime != 0
                              for value in small_rows[digit + 1][1:])
            edge_count = small_count * digit_product(Q, prime)
        result += edge_count - 1
        number = Q
    return result


def check(limit):
    primes = [2, 3, 5, 7, 11]
    rows = first_kind_rows(max(limit, max(primes)))
    residual_checks = 0
    contact_checks = 0
    power_row_checks = 0
    for p in primes:
        for n in range(1, limit + 1):
            N = n - 1
            q = quotients(N, p)
            observed_contacts = 0
            for k in range(N + 1):
                value = rows[n][k + 1]
                L = lower_bound(N, k, p)
                val = valuation(value, p)
                assert val >= L, (p, n, k, val, L)
                observed_contacts += val == L
                if k in q:
                    assert val == L, ("vertex", p, n, k, val, L)
                for a in range(len(q) - 1):
                    if q[a + 1] <= k <= q[a]:
                        assert L == sum(q[1:a + 1]) - a * k
                        predicted = edge_residue(N, k, p, a, rows)
                        actual = (value // p ** L) % p
                        assert actual == predicted, (p, n, k, a, actual, predicted)
                        residual_checks += 1
            assert observed_contacts == contact_count(N, p, rows), (p, n)
            contact_checks += 1
        n = p
        exponent = 1
        while n <= limit:
            power_indices = {p ** r for r in range(exponent + 1)}
            for m in range(1, n + 1):
                L = lower_bound(n - 1, m - 1, p)
                val = valuation(rows[n][m], p)
                assert (val == L) == (m in power_indices), ("power row", p, n, m)
                if m in power_indices:
                    r = next(r for r in range(exponent + 1) if p ** r == m)
                    geometric_sum = (n - m) // (p - 1)
                    expected_val = geometric_sum - (exponent - r) * m
                    assert val == expected_val
                    assert rows[n][m] // p ** val % p == (-1) ** geometric_sum % p
                power_row_checks += 1
            exponent += 1
            n *= p
    example_N = 24
    example_k = 4
    result = {
        "max_n": limit,
        "primes": primes,
        "edge_residue_checks": residual_checks,
        "row_contact_count_checks": contact_checks,
        "prime_power_coefficient_checks": power_row_checks,
        "example_c25_5": {
            "value": rows[25][5] if limit >= 25 else None,
            "v2": valuation(rows[25][5], 2) if limit >= 25 else None,
            "bound": lower_bound(example_N, example_k, 2),
        },
        "example_n16_v2": [valuation(rows[16][m], 2) for m in range(1, 17)]
                           if limit >= 16 else None,
        "example_n16_lower": [lower_bound(15, m - 1, 2) for m in range(1, 17)]
                              if limit >= 16 else None,
        "status": "all exact checks passed",
    }
    return result


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--max-n", type=int, default=250)
    args = parser.parse_args()
    assert args.max_n >= 1
    print(json.dumps(check(args.max_n), indent=2))

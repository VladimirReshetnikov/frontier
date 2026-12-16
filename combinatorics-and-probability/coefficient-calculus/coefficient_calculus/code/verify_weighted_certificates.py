#!/usr/bin/env python3
"""Exact checks for weighted lower-set interpolation.

Standard-library only. This checks finite instances; it is not a substitute
for the general proofs in weighted_certificates.md.
"""

from fractions import Fraction
from itertools import product
from math import comb, factorial, prod
import json


def lower_set(weights, budget):
    """All nonnegative exponent vectors of weighted degree at most budget."""
    if not weights:
        return [()]
    ans = []
    for first in range(budget // weights[0] + 1):
        for tail in lower_set(weights[1:], budget - weights[0] * first):
            ans.append((first,) + tail)
    return sorted(ans, key=lambda alpha: (sum(alpha), alpha))


def partition_number(n):
    values = [1] + [0] * n
    for part in range(1, n + 1):
        for size in range(part, n + 1):
            values[size] += values[size - part]
    return values[n]


def signed_stirling_table(n):
    table = [[0] * (n + 1) for _ in range(n + 1)]
    table[0][0] = 1
    for i in range(n):
        for j in range(i + 2):
            table[i + 1][j] = (table[i][j - 1] if j else 0) - i * table[i][j]
    return table


def evaluate(coefficients, point):
    return sum(c * prod(a ** b for a, b in zip(point, exponent))
               for exponent, c in coefficients.items())


def reconstruct(weights, budget, values):
    """Recover monomial coefficients using finite differences and Stirling."""
    indices = lower_set(weights, budget)
    stirling = signed_stirling_table(max([0] + [max(a, default=0) for a in indices]))
    recovered = {alpha: Fraction(0) for alpha in indices}
    newton = {}
    for beta in indices:
        difference = 0
        for alpha in product(*(range(b + 1) for b in beta)):
            difference += ((-1) ** (sum(beta) - sum(alpha))
                           * prod(comb(b, a) for a, b in zip(alpha, beta))
                           * values[alpha])
        c = Fraction(difference, prod(factorial(b) for b in beta))
        newton[beta] = c
        for gamma in product(*(range(b + 1) for b in beta)):
            recovered[gamma] += c * prod(stirling[b][g] for b, g in zip(beta, gamma))
    return recovered, newton


def complete_bell_coefficients(n):
    """Multiplicity definition, then x1=1. Coefficients are exact integers."""
    weights = tuple(range(2, n + 1))
    coefficients = {}
    for beta in lower_set(weights, n):
        a1 = n - sum(w * b for w, b in zip(weights, beta))
        denominator = factorial(a1)
        for w, b in zip(weights, beta):
            denominator *= factorial(b) * factorial(w) ** b
        assert factorial(n) % denominator == 0
        coefficients[beta] = factorial(n) // denominator
    return coefficients


def partial_bell_coefficients(n, k):
    """Multiplicity definition, then x1=x2=1 in the near-diagonal range."""
    defect = n - k
    assert 0 <= defect <= k
    weights = tuple(range(2, defect + 1))  # j-1 for variables x_j, j>=3
    coefficients = {}
    for beta in lower_set(weights, defect):
        a2 = defect - sum(w * b for w, b in zip(weights, beta))
        a1 = k - defect + sum((w - 1) * b for w, b in zip(weights, beta))
        denominator = factorial(a1) * factorial(a2) * 2 ** a2
        for w, b in zip(weights, beta):
            denominator *= factorial(b) * factorial(w + 1) ** b
        assert factorial(n) % denominator == 0
        coefficients[beta] = factorial(n) // denominator
    return coefficients


def valuation(n, p):
    out = 0
    while n and n % p == 0:
        n //= p
        out += 1
    return out


def run_checks():
    checked_complete = []
    checked_partial = []
    checked_arithmetic = []
    for n in range(1, 13):
        weights = tuple(range(2, n + 1))
        indices = lower_set(weights, n)
        assert len(indices) == partition_number(n)
        # Direct Bell monomial coefficients vs interpolation from evaluations.
        expected = complete_bell_coefficients(n)
        values = {alpha: evaluate(expected, alpha) for alpha in indices}
        recovered, newton = reconstruct(weights, n, values)
        assert recovered == expected
        assert all(c.denominator == 1 for c in newton.values())
        checked_complete.append(n)
        # Prime valuations of determinant: diagonal factorials vs partitions.
        for p in (2, 3, 5, 7):
            direct = sum(valuation(prod(factorial(a) for a in alpha), p)
                         for alpha in indices)
            counted = 0
            for j in range(2, n + 1):
                power = p
                while j * power <= n:
                    for a in range(1, n // (j * power) + 1):
                        counted += partition_number(n - j * a * power)
                    power *= p
            assert direct == counted
        checked_arithmetic.append(n)
    for n in range(2, 17):
        for k in range((n + 1) // 2, n + 1):
            defect = n - k
            weights = tuple(range(2, defect + 1))
            indices = lower_set(weights, defect)
            assert len(indices) == partition_number(defect)
            expected = partial_bell_coefficients(n, k)
            values = {alpha: evaluate(expected, alpha) for alpha in indices}
            recovered, _ = reconstruct(weights, defect, values)
            assert recovered == expected
            checked_partial.append((n, k))
    # Fifth reversion coefficient, normalized by a2=1.
    inverse5 = {(0, 0, 0): 14, (1, 0, 0): -21, (2, 0, 0): 3,
                (0, 1, 0): 6, (0, 0, 1): -1}
    nodes5 = lower_set((2, 3, 4), 4)
    data5 = {alpha: evaluate(inverse5, alpha) for alpha in nodes5}
    recovered5, _ = reconstruct((2, 3, 4), 4, data5)
    assert recovered5 == inverse5
    return {
        "status": "all exact checks passed",
        "complete_bell_degrees": checked_complete,
        "near_diagonal_partial_bell_cases": len(checked_partial),
        "determinant_valuation_degrees": checked_arithmetic,
        "primes": [2, 3, 5, 7],
        "inverse_degree_5_nodes_and_values": [
            {"node": alpha, "value": data5[alpha]} for alpha in nodes5
        ],
    }


if __name__ == "__main__":
    print(json.dumps(run_checks(), indent=2))

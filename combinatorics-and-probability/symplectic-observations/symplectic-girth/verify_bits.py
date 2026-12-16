"""Exact finite checks for the orthogonality-bit information coefficients."""

from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import prod


def check_cycle(length):
    # Ternary cyclic orientation. Odd cycles allow all nonzero frequencies.
    weights = [
        w for w in product((1, 2), repeat=length)
        if length % 2 or prod(w[::2]) % 3 == prod(w[1::2]) % 3
    ]
    counts = defaultdict(int)
    sums = defaultdict(int)
    squares = 0
    for y in product(range(3), repeat=length):
        zeros = sum(sum(a * b for a, b in zip(t, y)) % 3 == 0 for t in weights)
        # t and -t occur together, each nonzero phase contributes a pair summing to -1.
        sign_sum = Fraction(3 * zeros - len(weights), 2)
        flags = tuple(a == 0 for a in y)
        counts[flags] += 1
        sums[flags] += sign_sum
        squares += sign_sum * sign_sum
    full = Fraction(squares, 3**length)
    flag = sum(Fraction(sums[key]**2, n) for key, n in counts.items()) / 3**length
    assert full == len(weights)
    for key, n in counts.items():
        predicted = Fraction(len(weights) * prod(2 if zero else -1 for zero in key), 2**length)
        assert sums[key] / n == predicted
    assert flag == Fraction(len(weights)**2, 2**length)
    print(f"F_3 cycle length {length}: full {full}, zero-pattern {flag}, retained {flag/full}")


if __name__ == "__main__":
    for ell in (3, 4, 5, 6, 7):
        check_cycle(ell)

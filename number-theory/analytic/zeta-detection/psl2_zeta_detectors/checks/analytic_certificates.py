"""Verify the small-field character identities and PSL(2,19) separating witnesses.

Python 3.10+, standard library. For each subgroup K and linear character lambda,
the coordinate at order n is the sum of the values of lambda on elements of
order n in K, divided by |K|. Summing over generators of each cyclic subgroup
gives the rational Galois average used here.

The permutation characters and Galois-averaged induced characters in the three
identities have equal values on all elements of a given order. Cyclic subgroups
of a given semisimple order are conjugate, and the two unipotent classes in
these prime fields are interchanged by inversion. Thus coordinates grouped by
order check the character identity pointwise. A separate test pairs every
identity with every ordinary irreducible row.
"""
from collections import Counter
from fractions import Fraction
from math import gcd

from exceptional import (
    character_table, divisors, order_average, phi, ramanujan_mean,
)


def normalize(counts, order):
    return {n: Fraction(value, order) for n, value in counts.items()}


def cyclic(n, d=1):
    """Galois average of the linear characters of order d on a cyclic group."""
    counts = Counter()
    for j in range(n):
        counts[n // gcd(j, n)] += ramanujan_mean(d, j)
    return normalize(counts, n)


def affine(q, c, d=1):
    """The complement has order c and the quotient character has order d."""
    counts = Counter({1: 1, q: q - 1})
    for j in range(1, c):
        counts[c // gcd(j, c)] += q * ramanujan_mean(d, j)
    return normalize(counts, q * c)


def dihedral(n, reflection=1, rotation=1):
    """The group has n rotations. The linear character takes the given signs."""
    counts = Counter()
    for j in range(n):
        counts[n // gcd(j, n)] += rotation**j
        counts[2] += reflection * rotation**j
    return normalize(counts, 2 * n)


def full_group(q):
    """Proportions of element orders in PSL(2,q) for the three prime fields."""
    a, b = (q - 1) // 2, (q + 1) // 2
    counts = {1: 1, q: q*q - 1}
    for torus, number in [(a, q*b), (b, q*a)]:
        for n in divisors(torus):
            if n > 1:
                counts[n] = number * phi(n)
    order = q * (q*q - 1) // 2
    assert sum(counts.values()) == order
    return normalize(counts, order)


A4 = normalize({1: 1, 2: 3, 3: 8}, 12)
A4_NONTRIVIAL = normalize({1: 1, 2: 3, 3: -4}, 12)
A5 = normalize({1: 1, 2: 15, 3: 20, 5: 24}, 60)


def verify_identity(q, multiplier, terms):
    totals = Counter()
    for coefficient, vector in terms:
        for n, value in vector.items():
            totals[n] += coefficient * value
    for n in full_group(q):
        expected = multiplier if n == 1 else 0
        assert totals[n] == expected

    for character in character_table(q).values():
        inner_product = sum(
            coefficient * sum(weight * order_average(q, q, character, n)
                              for n, weight in vector.items())
            for coefficient, vector in terms
        )
        assert inner_product == multiplier * character.degree
    print(f"q={q}: identity verified by element orders and irreducible rows")


def subgroup_linear_characters():
    """Dickson subgroup types for PSL(2,19), up to identical order averages."""
    groups = {}
    for n in (1, 2, 3, 5, 9, 10, 19):
        groups[f"C{n}"] = [cyclic(n, d) for d in divisors(n)]
    for n in (2, 3, 5, 9, 10):
        rotation_signs = (-1, 1) if n % 2 == 0 else (1,)
        groups[f"D{2*n}"] = [
            dihedral(n, reflection, rotation)
            for reflection in (-1, 1)
            for rotation in rotation_signs
        ]
    for c in (3, 9):
        groups[f"C19:C{c}"] = [affine(19, c, d) for d in divisors(c)]
    groups["A4"] = [A4, A4_NONTRIVIAL]
    groups["A5"] = [A5]
    groups["G"] = [full_group(19)]
    return groups


def verify_obstruction(values, expected_multiplicities):
    q = 19
    orders = (1, 2, 3, 5, 9, 10, 19)
    weights = dict(zip(orders, values))
    assert len(values) == len(orders)

    def pair(vector):
        return sum(weights[n] * value for n, value in vector.items())

    minima = {}
    for name, vectors in subgroup_linear_characters().items():
        minima[name] = min(pair(vector) for vector in vectors)
        assert minima[name] >= 0
    assert pair(A4) == 0 and weights[1] > 0

    proportions = full_group(q)
    multiplicities = []
    for character in character_table(q).values():
        multiplicities.append(sum(
            weights[n] * size * order_average(q, q, character, n)
            for n, size in proportions.items()
        ))
    assert multiplicities == expected_multiplicities
    assert all(value.denominator == 1 for value in multiplicities)
    print(f"PSL(2,19) obstruction of degree {weights[1]} verified.")
    print("Minimum linear-character multiplicities per subgroup:")
    print("  " + ", ".join(f"{key}={value}" for key, value in minima.items()))


if __name__ == "__main__":
    verify_identity(3, 1, [(1, dihedral(2)), (3, cyclic(3)), (-3, A4)])
    # In q=11 the Galois mean of the order-five twists is (P1 + P2)/2.
    verify_identity(11, 1, [
        (10, A4), (5, dihedral(6)), (11, affine(11, 5)),
        (-6, affine(11, 5, 5)), (-20, A5), (-5, full_group(11)),
    ])
    # In q=19 the Galois mean of the order-three twists is P3.
    verify_identity(19, 2, [
        (36, A4), (11, cyclic(19)), (-18, dihedral(9)),
        (-27, affine(19, 3)), (-18, affine(19, 9, 3)),
    ])
    verify_obstruction(
        [8, 0, -1, 3, 2, 5, 8],
        [3, -1, 1, 1, 0, 1, -1, 0, -1, 0, 0, 0],
    )
    verify_obstruction(
        [96, 0, -12, 6, 0, 0, 96],
        [10, -2, 12, 12, 8, 12, -9, -9, -9, -9, -6, -6],
    )

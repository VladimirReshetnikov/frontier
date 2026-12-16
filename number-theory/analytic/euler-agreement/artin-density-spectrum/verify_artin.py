#!/usr/bin/env python3
"""Finite checks for complete Euler-factor agreement in the Artin constructions.

Eigenvalues are integer phases modulo L, representing exp(2*pi*i*a/L).
In an ordinary block the abelian subgroup is C_q x C_r. At (x,y) the
left and right induced spectra are {xy,(xy)^(-1)} and {x/y,y/x}.
The paper's base coordinates u,v are x^2,y^2 here. Squaring permutes
each odd-order cyclic factor. Its second inducing character y/x yields
the same inverse-pair spectrum as x/y. Every element in the inversion
coset has spectrum {+1,-1} on both sides.
The left/right order is retained until the final sorted-multiset comparison.
A tag shifts its own block on both sides. The global twist shifts the right
side only. In odd degree chi multiplies the right anchor block and the
right singleton is chi^(-2), so the complete determinants agree initially.

Execute with Python 3.8 or later. All probabilities and phase comparisons
are exact. The checks use finite groups and do not sample rational primes.
"""
from collections import Counter
from fractions import Fraction
from functools import reduce
from itertools import product
from math import gcd


def common_modulus(*orders):
    return reduce(lambda a, b: a * b // gcd(a, b), orders, 2)


def roots(order, modulus):
    assert modulus % order == 0
    return range(0, modulus, modulus // order)


def pair(angle, modulus):
    return tuple(sorted((angle % modulus, -angle % modulus)))


def shift(spectrum, angle, modulus):
    return tuple(sorted((entry + angle) % modulus for entry in spectrum))


def block_law(q, r, modulus):
    """Count each eigenvalue-multiset pair in the group of order 2qr."""
    outcomes = Counter()
    for x, y in product(roots(q, modulus), roots(r, modulus)):
        outcomes[pair(x + y, modulus), pair(x - y, modulus)] += 1
    reflection_spectrum = (0, modulus // 2)
    outcomes[reflection_spectrum, reflection_spectrum] += q * r
    assert sum(outcomes.values()) == 2 * q * r
    return outcomes


def agreement(outcomes):
    total = sum(outcomes.values())
    matching = sum(count for (left, right), count in outcomes.items() if left == right)
    return Fraction(matching, total)


def block_formula(q, r):
    return 1 - Fraction((q - 1) * (r - 1), 2 * q * r)


def twist_check(outcomes, dimension, order, modulus):
    """Independently cross every finite outcome with every global twist."""
    assert gcd(dimension, order) == 1
    matched = 0
    for (left, right), count in outcomes.items():
        assert sum(left) % modulus == sum(right) % modulus
        for angle in roots(order, modulus):
            if left == shift(right, angle, modulus):
                assert angle == 0
                matched += count
    fraction = Fraction(matched, order * sum(outcomes.values()))
    assert fraction == agreement(outcomes) / order
    return fraction


def degree_two():
    for q, r in ((3, 3), (3, 9), (9, 3), (5, 15)):
        modulus = common_modulus(q, r, 7)
        outcomes = block_law(q, r, modulus)
        assert agreement(outcomes) == block_formula(q, r)
        assert twist_check(outcomes, 2, 7, modulus) == block_formula(q, r) / 7
    print("Degree 2: block and global twist formulas passed for 4 order pairs.")


def degree_three():
    p = 5
    modulus = common_modulus(3, p, 7)
    law = block_law(3, 3, modulus)
    outcomes = Counter()
    tag_slices = {angle: Counter() for angle in roots(p, modulus)}
    for (left, right), count in law.items():
        for chi, tag in product(roots(3, modulus), roots(p, modulus)):
            left_total = tuple(sorted(left + (tag,)))
            right_anchor = shift(right, chi, modulus)
            right_total = tuple(sorted(right_anchor + ((tag - 2 * chi) % modulus,)))
            observed = (left_total, right_total)
            outcomes[observed] += count
            tag_slices[tag][observed] += count
    generic = block_formula(3, 3) / 3
    assert generic == Fraction(7, 27)
    assert agreement(tag_slices[0]) == Fraction(11, 27)
    assert all(agreement(part) == generic for tag, part in tag_slices.items() if tag)
    assert agreement(outcomes) == generic + Fraction(4, 27 * p)

    # chi = omega, x = omega and y = 1 give equal anchor spectra before
    # twisting. The released singleton repairs the mismatching twisted block.
    omega = modulus // 3
    anchor = pair(omega, modulus)
    twisted_anchor = shift(anchor, omega, modulus)
    assert anchor != twisted_anchor
    assert 0 != (-2 * omega) % modulus
    assert sorted(anchor + (0,)) == sorted(twisted_anchor + ((-2 * omega) % modulus,))
    global_agreement = twist_check(outcomes, 3, 7, modulus)
    print(f"Degree 3: generic {generic}, released 11/27, p=5 {agreement(outcomes)}, "
          f"global order 7 {global_agreement}.")


def degree_four():
    p = 5
    modulus = common_modulus(3, p, 7)
    law = block_law(3, 3, modulus)
    outcomes = Counter()
    tag_slices = {angle: Counter() for angle in roots(p, modulus)}
    for ((left, right), count), ((left_anchor, right_anchor), anchor_count) in product(
            law.items(), repeat=2):
        for tag in roots(p, modulus):
            left_total = tuple(sorted(left_anchor + shift(left, tag, modulus)))
            right_total = tuple(sorted(right_anchor + shift(right, tag, modulus)))
            observed = (left_total, right_total)
            outcomes[observed] += count * anchor_count
            tag_slices[tag][observed] += count * anchor_count
    generic = block_formula(3, 3) ** 2
    assert generic == Fraction(49, 81)
    assert agreement(tag_slices[0]) == Fraction(51, 81)
    assert all(agreement(part) == generic for tag, part in tag_slices.items() if tag)
    assert agreement(outcomes) == generic + Fraction(2, 81 * p)

    # Opposite failures occur with strictly positive mass. Their two multisets
    # coincide exactly when they are allowed to exchange eigenvalues.
    trivial, nontrivial = pair(0, modulus), pair(modulus // 3, modulus)
    assert law[trivial, nontrivial] == law[nontrivial, trivial] == 2
    assert sorted(trivial + nontrivial) == sorted(nontrivial + trivial)
    tag = modulus // p
    assert sorted(shift(trivial, tag, modulus) + nontrivial) != sorted(
        shift(nontrivial, tag, modulus) + trivial)
    global_agreement = twist_check(outcomes, 4, 7, modulus)
    print(f"Degree 4: generic {generic}, released {agreement(tag_slices[0])}, "
          f"p=5 {agreement(outcomes)}, global order 7 {global_agreement}.")


def partitions(n, smallest=1):
    if n == 0:
        yield ()
    else:
        for part in range(smallest, n + 1):
            for rest in partitions(n - part, part):
                yield (part,) + rest


def cycle_bounds():
    """Compare all pairs of cycle partitions using the rational-length bound.

    A k-cycle contributes tau(k)-1 nontrivial cyclotomic constituents.
    The shared fixed part before scalar quotient has rank at most the
    smaller number of cycles on the two sides.
    """
    tau = {k: sum(k % j == 0 for j in range(1, k + 1)) for k in range(1, 19)}
    total = 0
    for n in range(1, 19):
        profiles = [(len(parts), sum(tau[k] - 1 for k in parts))
                    for parts in partitions(n)]
        maximum = max(a + b + min(i, j) for (i, a), (j, b) in product(profiles, repeat=2))
        assert maximum == (3 * n) // 2
        total += len(profiles) ** 2
    print(f"Cycle constituents: maximum floor(3n/2) for n=1,...,18 "
          f"({total:,} partition pairs).")


if __name__ == "__main__":
    degree_two()
    degree_three()
    degree_four()
    cycle_bounds()

#!/usr/bin/env python3
"""Exact finite checks for Euler-factor disagreement densities. Python 3.8+."""

from fractions import Fraction as F
from itertools import product
from math import gcd, prod


def agreement_formula(orders, tag_orders):
    return ((1 + sum(F(d - 1, p) for d, p in zip(orders, tag_orders)))
            / F(prod(orders)))


def packets(chi, tags):
    # Exponents in Q/Z encode roots of unity via exp(2*pi*i*x).
    left = list(tags) + [sum(chi) % 1]
    right = [(x + c) % 1 for x, c in zip(tags, chi)] + [F(0)]
    return sorted(left), sorted(right)


def agreement_by_enumeration(orders, tag_orders):
    agree = total = 0
    for phases in product(*(range(d) for d in orders)):
        chi = tuple(F(a, d) for a, d in zip(phases, orders))
        for numerators in product(*(range(p) for p in tag_orders)):
            tags = tuple(F(b, p) for b, p in zip(numerators, tag_orders))
            left, right = packets(chi, tags)
            active = [i for i, phase in enumerate(chi) if phase]
            expected = not active or (len(active) == 1 and tags[active[0]] == 0)
            assert (left == right) == expected
            agree += left == right
            total += 1
    return F(agree, total)


def log_table(modulus, generator):
    exponents = {}
    value = 1
    while value not in exponents:
        exponents[value] = len(exponents)
        value = value * generator % modulus
    assert len(exponents) == sum(gcd(a, modulus) == 1 for a in range(modulus))
    return exponents


def dirichlet_example():
    # Characters on units mod 77 via the Chinese remainder theorem. The
    # primitive roots 3 mod 7 and 2 mod 11 give local logarithms u,v.
    log7, log11 = log_table(7, 3), log_table(11, 2)
    disagree = total = 0
    for a in range(77):
        if gcd(a, 77) != 1:
            continue
        u, v = log7[a % 7], log11[a % 11]
        chi = (F(u % 2, 2), F(v % 2, 2))
        tags = (F(u % 3, 3), F(v % 5, 5))
        left, right = packets(chi, tags)
        disagree += left != right
        total += 1
    assert F(disagree, total) == 1 - agreement_formula((2, 2), (3, 5))
    print(f"Dirichlet packets modulo 77: {disagree}/{total} reduced classes disagree.")


def prime_conductor_example():
    # Twist both sides by the same primitive generator psi. Exponents in
    # cyclic character group mod 211 come from d=(2,3), tags=(5,7).
    left, right = (43, 31, 176), (148, 101, 1)
    logs = log_table(211, 2)
    assert len(set(left + right)) == 6 and 0 not in left + right
    disagree = sum(sorted((k * u) % 210 for k in left)
                   != sorted((k * u) % 210 for k in right)
                   for u in logs.values())
    assert F(disagree, 210) == 1 - agreement_formula((2, 3), (5, 7))
    print(f"Six distinct primitive characters modulo 211: {disagree}/210 classes disagree.")


def degree_four_witnesses():
    # u,v,w below are arguments divided by 2*pi. Each positive example
    # is paired with one failed specialization of the parameter released.
    def matches(s, u, v, w):
        left = (F(0), u, w, w + v)
        multiplier = (F(1, 4), F(-1, 4), F(1, 2), F(1, 2))
        return (sorted(a % 1 for a in left)
                == sorted((a + s * b) % 1 for a, b in zip(left, multiplier)))

    i, minus_i, minus_one = F(1, 4), F(3, 4), F(1, 2)
    assert matches(1, minus_i, i, i) and not matches(1, minus_i, i, F(1, 7))
    assert matches(1, i, minus_one, F(1, 11)) and not matches(1, i, F(1, 7), F(1, 11))
    assert matches(2, minus_one, F(1, 7), F(1, 11)) and not matches(2, F(1, 13), F(1, 7), F(1, 11))
    print("Degree-four accumulation at 3/4: three strictness witnesses checked.")


def degree_two_index_check():
    # The projection onto cyclic coordinates i,j has fiber-product order ij/t.
    # Normalize eigenvalues as (1,z/(uv)) versus (1/u,1/v).
    cases = 0
    for d, i, j in product(range(1, 5), range(1, 9), range(1, 9)):
        for t in range(1, gcd(i, j) + 1):
            if i % t or j % t:
                continue
            agree = total = 0
            for a, b, c in product(range(i), range(j), range(d)):
                if (a - b) % t:
                    continue
                u, v, z = F(a, i), F(b, j), F(c, d)
                left = sorted((F(0), (z - u - v) % 1))
                right = sorted(((-u) % 1, (-v) % 1))
                agree += left == right
                total += 1
            assert F(agree, total) == F(i + j - t, d * i * j)
            cases += 1
    print(f"Degree-two index formula: {cases} finite fiber products checked.")


def main():
    # Degree one is checked directly against the cyclic character formula.
    for order in range(1, 12):
        assert F(sum(a != 0 for a in range(order)), order) == 1 - F(1, order)
    print("Degree one: cyclic examples of orders 1 through 11 checked.")
    for orders, tags in (((2,), (3,)), ((3,), (2,)), ((2, 2), (3, 5)),
                         ((2, 3), (5, 7)), ((4, 2), (3, 5))):
        prediction = agreement_formula(orders, tags)
        assert agreement_by_enumeration(orders, tags) == prediction
        print(f"Degree {len(orders) + 1}, orders {orders}, tags {tags}: "
              f"disagreement {1 - prediction}.")
    dirichlet_example()
    prime_conductor_example()
    degree_four_witnesses()
    degree_two_index_check()


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Exact checks for the degree-four virtual characters of PSL(2) in characteristic at least five.

With no options, check all qualifying prime powers from 11 to 1000, plus
q=7 for the nonsplit-only example. --limit changes the upper bound. No dependencies.
"""
import argparse
from collections import Counter
from fractions import Fraction
from math import gcd, isqrt


# Coefficients of the cyclotomic polynomials, constant coefficient first.
PHI = {1: (-1, 1), 2: (1, 1), 3: (1, 1, 1), 4: (1, 0, 1),
       5: (1, 1, 1, 1, 1)}
SMALL = {7: ((0, 1), (1, 2)), 11: ((1, 2), (2, 3)),
         13: ((2, 3), (1, 2)), 17: ((1, 2), (1, 3)),
         19: ((1, 3), (1, 2))}


def is_prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def weights(indices, modulus):
    return Counter(s * i % modulus for i in indices for s in [-1, 1])


def exact_small_value(indices, order, k):
    """Value as an element of Z[x]/Phi_order, requiring a scalar result."""
    c = [0] * order
    for i in indices:
        c[k * i % order] += 1
        c[-k * i % order] += 1
    poly = PHI[order]
    while len(c) >= len(poly):
        shift = len(c) - len(poly)
        lead = c[-1]
        for i, value in enumerate(poly):
            c[shift + i] -= lead * value
        c.pop()
    assert all(v == 0 for v in c[1:])
    return c[0]


def field_size(n):
    """Return (prime, exponent) or None."""
    for p in range(2, n + 1):
        if n % p == 0:
            exponent = 0
            while n % p == 0:
                n //= p
                exponent += 1
            return (p, exponent) if n == 1 else None


def check_trace_sum(q, r, projective_general, split, nonsplit):
    """Both linear characters for PGL, the trivial character for PSL.

    This check also applies to an A5 in defining characteristic five.
    """
    a = (q - 1) // 2
    b = a + 1
    delta = 1 if projective_general else 2
    sizes = [(r - 1) // delta, (r + 1) // delta]
    counts = [r * (r + 1) // 2, r * (r - 1) // 2]
    group_order = r * (r * r - 1) // delta
    for sign in range(2 if projective_general else 1):
        trace_sum = 4 * r * r  # identity and all nonidentity unipotents.
        total_matches = 0
        for t, count in zip(sizes, counts):
            assert (a % t == 0) != (b % t == 0)
            idx = split if a % t == 0 else nonsplit
            target = t // 2 if sign else 0
            matches = weights(idx, t)[target]
            total_matches += matches
            trace_sum += count * (t * matches - 4)
        value = Fraction(trace_sum, group_order)
        assert 2 * value == total_matches
        assert value >= 0 and value.denominator == 1


def check_field(q):
    p, exponent = field_size(q)
    assert p >= 5
    split, nonsplit = SMALL.get(q, ((2, 9), (2, 9)))
    a = (q - 1) // 2
    b = a + 1
    assert q == 7 or all(i % a for i in split)
    assert all(i % b for i in nonsplit)
    # At a quadratic parameter P or C denotes the full sum of the two
    # exceptional rows. Its table values continue the ordinary series row.
    assert 2 * (q + 1) - 2 * (q - 1) == 4
    assert 2 * 1 - 2 * (-1) == 4  # Both nonidentity unipotent classes.

    def trace(d):
        if d == 1:
            return 4
        assert (a % d == 0) != (b % d == 0)
        idx = split if a % d == 0 else nonsplit
        values = {exact_small_value(idx, d, k)
                  for k in range(1, d) if gcd(k, d) == 1}
        assert len(values) == 1
        return values.pop()

    # In the representation rings of T_s and T_n, cancellation of the
    # regular summands leaves the four indicated nonnegative weights.
    # For a nonidentity Weyl coset all elements are involutions; trace zero
    # identifies the restriction with two induced torus characters.
    # The split weights inflated to B also give the same character there.
    assert trace(2) == 0
    for t, idx in [(a, split), (b, nonsplit)]:
        w = weights(idx, t)
        assert sum(w.values()) == 4
        assert all(w[k] == w[-k % t] for k in w)
        if q != 7 or t == b:
            assert w[0] == 0

    # Target values computed from explicit permutation actions. On A4 use
    # its four-point action. On S4 use standard plus sign. On A5 subtract
    # the trivial line from its five-point action. Cycle types check both
    # involution classes of S4 and both fifth-order classes of A5.
    actions = [('A4', [(1, 4), (2, 0), (3, 1)])]
    if q % 8 in (1, 7):
        s4 = [([1, 1, 1, 1], 1), ([2, 1, 1], 2), ([2, 2], 2),
              ([3, 1], 3), ([4], 4)]
        actions.append(('S4', [(d, cyc.count(1) - 1 + (-1) ** (4 - len(cyc)))
                               for cyc, d in s4]))
    if p != 5 and q % 5 in (1, 4):
        a5 = [([1, 1, 1, 1, 1], 1), ([2, 2, 1], 2),
              ([3, 1, 1], 3), ([5], 5)]
        actions.append(('A5', [(d, cyc.count(1) - 1) for cyc, d in a5]))
    for name, table in actions:
        for d, target in table:
            assert trace(d) == target, (q, name, d, target)
    # Same-characteristic subfield groups, including G itself. The
    # defining-characteristic A5 is included as the case r=5.
    for e in range(1, exponent + 1):
        if exponent % e == 0:
            r = p ** e
            check_trace_sum(q, r, False, split, nonsplit)
            if (exponent // e) % 2 == 0:
                check_trace_sum(q, r, True, split, nonsplit)
    return split, nonsplit


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--limit', type=int, default=1000)
    limit = parser.parse_args().limit
    assert limit >= 23
    print('q=7 nonsplit-only example:', check_field(7))
    count = primes = 0
    for q in range(11, limit + 1, 2):
        field = field_size(q)
        if field is not None and field[0] >= 5:
            idx = check_field(q)
            primes += int(is_prime(q))
            count += 1
            if q < 23:
                print(f'q={q}: split and nonsplit indices {idx}')
    print(f'Checked simultaneous degree-four examples at all {count} qualifying fields '
          f'from 11 through {limit} ({primes} prime fields).')

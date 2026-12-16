#!/usr/bin/env python3
"""Exact finite tests for Sections 9 to 11. Uses the standard library only."""
from collections import Counter
from math import gcd
from fractions import Fraction as Q


def rank(rows):
    """Rank over Q by incremental elimination."""
    pivots = {}
    for row in rows:
        v = list(map(Q, row))
        for j in range(len(v)):
            if not v[j]:
                continue
            if j not in pivots:
                pivots[j] = [x / v[j] for x in v]
                break
            v = [x - v[j] * y for x, y in zip(v, pivots[j])]
    return len(pivots)


def divisors(n):
    return [d for d in range(1, n + 1) if n % d == 0]


def units(n):
    return [i for i in range(n) if gcd(n, i) == 1]


def characters(n):
    """Enumerate all characters into the group of phi(n)-th roots of unity.

    Encode values by additive exponents. Extend from a subgroup H along
    H < H<g> by assigning an exponent c to g subject to t*c = chi(g**t),
    where t is the order modulo H.
    """
    U = units(n)
    M = len(U)

    def extend(chi):
        if len(chi) == M:
            yield chi
            return
        g = next(a for a in U if a not in chi)
        powers = [1 % n]
        h = g
        while h not in chi:
            powers.append(h)
            h = h * g % n
        for c in range(M):
            if len(powers) * c % M == chi[h]:
                enlarged = {a * b % n: (chi[a] + j*c) % M
                            for j, b in enumerate(powers) for a in chi}
                assert len(enlarged) == len(chi) * len(powers)
                yield from extend(enlarged)
    yield from extend({1 % n: 0})


def character_checks(n, primitive):
    U = units(n)
    m = len(U)
    seen = set()
    counts = Counter()
    for chi in characters(n):
        exponents = tuple(chi[a] for a in U)
        assert exponents not in seen
        seen.add(exponents)
        assert all(chi[a*b % n] == (chi[a] + chi[b]) % m
                   for a in U for b in U)
        through = [d for d in divisors(n)
                   if all(chi[a] == 0 for a in U if (a-1) % d == 0)]
        conductor = min(through)
        assert all(d % conductor == 0 for d in through)
        parity = int(chi[(-1) % n] != 0)
        counts[conductor, parity] += 1
    assert len(seen) == m
    for parity in (0, 1):
        expected = m//2 if n > 2 else 1-parity
        assert sum(counts[d, parity] for d in divisors(n)) == expected
        for d in divisors(n)[:-1]:
            assert counts[d, parity] == primitive[d, parity]
        primitive[n, parity] = expected - sum(
            primitive[d, parity] for d in divisors(n)[:-1])
        assert counts[n, parity] == primitive[n, parity]
    return counts[n, 0], counts[n, 1]


def gamma_checks(n):
    U = units(n)
    m = len(U)
    one = [n] * m
    # F[a] is n*f_(a/n) and H[a] is 2n times the centered weight.
    F = [[(-u*a) % n for u in U] for a in range(n)]
    H = [[2*y-n for y in row] for row in F]
    relations = []

    def relation(terms):
        r = [0] * (n-1)
        for a, coefficient in terms:
            assert 1 <= a < n
            r[a-1] += coefficient
        assert all(sum(c*H[a][j] for a, c in enumerate(r, 1) if c) == 0
                   for j in range(m))
        relations.append(r)

    for a in range(1, n):
        relation([(a, 1), (n-a, 1)])
        d = n//gcd(a, n)
        for i, u in enumerate(U):
            total = 0
            for j in range(1, d):
                b = a*j % n
                w = F[a][i] + F[b][i] - F[(a+b) % n][i]
                assert w == n * int((u*a % n) + (u*b % n) <= n)
                total += w
            assert total == d*F[a][i]
    for p in divisors(n):
        if len(divisors(p)) == 2:
            for a in range(1, n//p):
                relation([(a*p, 1)] + [(a+j*(n//p), -1) for j in range(p)])
    r = rank([one] + F[1:])
    centered = rank(H[1:])
    assert r == centered+1 == m//2+1
    assert rank(relations) == n-1-centered
    if n == 12:
        assert rank([one, F[4], F[3]]) == 3
        assert F[4] == [8, 4, 8, 4] and F[3] == [9, 9, 3, 3]
        assert F[1] == [11, 7, 5, 1]
        assert all(n+2*x == 2*y+2*z for x, y, z in zip(F[1], F[4], F[3]))
    return r, centered


def s3_checks():
    from itertools import permutations
    G = list(permutations(range(3)))
    identity = (0, 1, 2)
    c = (1, 0, 2)

    def mul(g, h):
        return tuple(g[i] for i in h)

    def sign(g):
        return (-1)**sum(g[i] > g[j] for i in range(3) for j in range(i+1, 3))

    def traces(g):
        return (1, sign(g), sum(g[i] == i for i in range(3)) - 1)

    def column(H):
        cosets = {frozenset(mul(g, h) for h in H) for g in G}
        perm = {g: sum(frozenset(mul(g, x) for x in C) == C
                       for C in cosets) for g in G}
        return [Q(sum(traces(g)[i]*perm[g] for g in G), 6) for i in range(3)]

    subgroups = [G, [g for g in G if sign(g) == 1], [identity, c], [identity]]
    rows = list(zip(*(column(H) for H in subgroups)))
    assert rows == [(1, 1, 1, 1), (0, 1, 0, 1), (0, 0, 1, 2)]
    assert all(2*r[0] - r[1] - 2*r[2] + r[3] == 0 for r in rows)
    for n in (2, 3):
        eps = (-1)**(n+1)
        keep = [i for i in range(3) if traces(identity)[i]+eps*traces(c)[i] > 0]
        assert keep == ([1, 2] if n == 2 else [0, 2])
        assert rank(rows[i] for i in keep) == 2
        assert rank([rows[2]]) == 1
    print("S3 permutation characters, parity rows and Artin relation passed.")



def main():
    if not __debug__:
        raise RuntimeError("Run without -O so the assertions are active.")
    primitive = {}
    print(" N  phi(N)   gamma rank   centered rank   primitive even   primitive odd")
    for n in range(1, 49):
        e, o = character_checks(n, primitive)
        r, h = gamma_checks(n) if n > 1 else ("-", "-")
        print(f"{n:2d}  {len(units(n)):6d}   {r:>10}   {h:>13}   {e:14d}   {o:13d}")
    s3_checks()
    print("All finite checks passed. No transcendence assertion was tested.")


if __name__ == "__main__":
    main()

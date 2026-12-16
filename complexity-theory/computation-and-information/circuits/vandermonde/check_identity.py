#!/usr/bin/env python3
"""Exact finite checks for the square Vandermonde permanent reduction.

Run with python3 check_identity.py (no dependencies). All arithmetic that
tests coefficients is in F_70001. These finite tests are not a proof.
"""
from itertools import combinations, permutations
from math import factorial, isqrt

P = 70001


def inv(x):
    return pow(x, -1, P)


def labels(m):
    """List (row label, charge, four times the mass)."""
    R = 10 * m * m
    S = 100 * R
    rows = []
    for i in range(m):
        a, b = R + i, 10 * R + m * i
        rows.extend([(('A', i), a, 1), (('B', i), b, 1),
                     (('a', i), S - a, 1), (('b', i), -S - b, 1)])
    for i in range(m):
        for j in range(m):
            c = -(11 * R + i + m * j)
            rows.extend([(('C', i, j), c, 2), (('D', i, j), -c, 2)])
    return rows, 1000 * R


def check_injections():
    """All injective assignments for m=1 via a column-by-column subset DP."""
    rows, L = labels(1)
    root = 2187
    assert pow(root, L, P) == 1
    assert all(pow(root, L // q, P) != 1 for q in (2, 5))
    ratios = [pow(root, c % L, P) for _, c, _ in rows]
    powers = [1] * len(rows)
    signs = [dict(C=1, D=-1).get(label[0], 0) for label, _, _ in rows]
    size = 1 << len(rows)
    # Descending target masks prevent a column being used more than once.
    steps = [(s, s ^ (1 << i), i) for s in reversed(range(1, size))
             for i in range(len(rows)) if s & (1 << i)]
    # Weighted sums of 1, u, u^2, where u = column(C) - column(D).
    # We defer modular reduction of the three arrays until readout.
    a, b, c = ([0] * size for _ in range(3))
    a[0] = 1
    samples = []
    for j in range(1, 7 * L + 1):
        powers = [x * y % P for x, y in zip(powers, ratios)]
        for s, r, i in steps:
            v = powers[i]
            a[s] += v * a[r]
            if signs[i]:
                e = signs[i] * j
                b[s] += v * (b[r] + e * a[r])
                c[s] += v * (c[r] + e * (2 * b[r] + e * a[r]))
            else:
                b[s] += v * b[r]
                c[s] += v * c[r]
        if j % L == 0:
            samples.append((a[-1] % P, b[-1] % P, c[-1] * inv(2) % P))

    # [w^k] multiplied by N^k has degree at most 2+k. Its highest
    # coefficient is the (2+k)-th forward difference divided by
    # (2+k)! L^(2+k). Check every consecutive interpolation window.
    for k, expected in enumerate((10, 0, inv(3))):
        values = [row[k] for row in samples]
        for _ in range(k + 2):
            values = [(b - a) % P for a, b in zip(values, values[1:])]
        assert set(values) == {expected * factorial(k + 2) * L**(k + 2) % P}
    print("m=1 direct injections, N=10000,...,70000: verified 10, 0, 1/3")


def tight_covers(m):
    rows, L = labels(m)
    position = {label: i for i, (label, _, _) in enumerate(rows)}

    def mask(*labels):
        return sum(1 << position[x] for x in labels)

    expected = set()
    for i in range(m):
        for j in range(m):
            A, B, a, b = ('A', i), ('B', j), ('a', i), ('b', j)
            C, D = ('C', i, j), ('D', i, j)
            expected.update([mask(A, B, a, b), mask(A, B, C),
                             mask(a, b, D), mask(C, D)])

    # Enumerate every possible resonant block of mass at most one.
    # Record its Möbius factor and the perturbations it contributes.
    blocks = {}
    for k in range(1, 5):
        for T in combinations(range(len(rows)), k):
            mass = sum(rows[i][2] for i in T)
            if mass <= 4 and sum(rows[i][1] for i in T) % L == 0:
                assert mass == 4
                labels_in_T = [rows[i][0] for i in T]
                edge = [x for x in labels_in_T if x[0] in 'CD']
                blocks[sum(1 << i for i in T)] = (
                    (-1)**(k - 1) * factorial(k - 1), edge if k == 3 else [])
    assert set(blocks) == expected

    def visit(left, sign, triples):
        if not left:
            plus = sorted(x[1:] for x in triples if x[0] == 'C')
            minus = sorted(x[1:] for x in triples if x[0] == 'D')
            assert plus == minus
            yield sign, plus
            return
        first = left & -left
        for T, (mu, extra) in blocks.items():
            if T & first and T & left == T:
                yield from visit(left ^ T, sign * mu, triples + extra)

    result = list(visit((1 << len(rows)) - 1, 1, []))
    assert len(result) == factorial(m) * 2**m
    return result


def mul(a, b):
    """Product of two equal-length coefficient lists, truncated."""
    return [sum(a[i] * b[k - i] for i in range(k + 1)) % P
            for k in range(len(a))]


def paired_moments(w):
    """Compute the product of the two leading moments independently."""
    n = len(w)
    term = [1] + [0] * (n - 1)
    plus, minus = term[:], term[:]
    for k in range(1, n):
        term = mul(term, w)
        u = inv(factorial(k + 1))
        plus = [(a + u * b) % P for a, b in zip(plus, term)]
        minus = [(a + (-1)**k * u * b) % P for a, b in zip(minus, term)]
    return mul(plus, minus)


def check_covers(m):
    covers = tight_covers(m)
    # Solve for w(t) = t + O(t^3) recursively. Its coefficient at 2k-1
    # changes [t^(2k)] of the paired moment with slope 1/6.
    w = [0, 1] + [0] * (2 * m - 1)
    for k in range(2, m + 1):
        w[2 * k - 1] = -6 * paired_moments(w)[2 * k] % P
    test_matrix = [[(i + 1)**j for j in range(m)] for i in range(m)]
    target = 0
    for perm in permutations(range(m)):
        entry = 1
        for i, j in enumerate(perm):
            entry *= test_matrix[i][j]
        target += entry

    def evaluate(series, z):
        paired = paired_moments(series)
        assert not any(paired[1::2])
        # Substitute t sqrt(1+z X_ij) for t in each even series.
        h = {(i, j): [a * pow(1 + z * x, k, P) % P
                      for k, a in enumerate(paired[::2])]
             for i, row in enumerate(test_matrix) for j, x in enumerate(row)}
        lhs, rhs = [0] * (m + 1), [0] * (m + 1)
        for signed_weight, edges in covers:
            term = [signed_weight] + [0] * m
            for ij in edges:
                term = mul(term, h[ij])
            lhs = [(a + b) % P for a, b in zip(lhs, term)]
        for perm in permutations(range(m)):
            term = [1] + [0] * m
            for ij in enumerate(perm):
                factor = [4 * v for v in h[ij]]
                factor[0] += 6
                term = mul(term, factor)
            rhs = [(a + b) % P for a, b in zip(rhs, term)]
        assert lhs == rhs
        return lhs[m]

    # Check the full series before inversion as well as the final extraction.
    raw = [0, 1] + [0] * (2 * m - 1)
    for z in range(m + 1):
        evaluate(raw, z)
    assert paired_moments(w) == [1, 0, inv(12)] + [0] * (2 * m - 2)
    values = [evaluate(w, z) for z in range(m + 1)]
    for _ in range(m):
        values = [(b - a) % P for a, b in zip(values, values[1:])]
    assert values[0] * inv(factorial(m)) % P == target * inv(3**m) % P
    print(f"m={m}: {len(covers)} covers, both moment identities and "
          f"per(X)/3^{m} = {target}/3^{m} verified modulo {P}")


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Please run without -O, since checks use assertions.")
    assert all(P % q for q in range(2, isqrt(P) + 1))
    check_injections()
    for order in range(1, 5):
        check_covers(order)

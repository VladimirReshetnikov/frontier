#!/usr/bin/env python3
"""Test the induction identity directly on conjugacy classes of PSL(2,q).

Python 3, standard library. The finite fields are given by explicit irreducible
polynomials. No character table of PSL(2,q) is used.
"""
from collections import Counter
from fractions import Fraction


def field_tables(polynomial):
    degree = len(polynomial) - 1
    q = 3 ** degree

    def digits(x):
        return [(x // (3 ** i)) % 3 for i in range(degree)]

    def encode(coefficients):
        return sum((c % 3) * (3 ** i) for i, c in enumerate(coefficients))

    def multiply(x, y):
        a, b = digits(x), digits(y)
        out = [0] * (2 * degree - 1)
        for i, ai in enumerate(a):
            for j, bj in enumerate(b):
                out[i + j] += ai * bj
        for k in range(len(out) - 1, degree - 1, -1):
            for j in range(degree):
                out[k - degree + j] -= polynomial[j] * out[k]
        return encode(out[:degree])

    add = [[encode([a + b for a, b in zip(digits(x), digits(y))])
            for y in range(q)] for x in range(q)]
    mul = [[multiply(x, y) for y in range(q)] for x in range(q)]
    inv = [None] + [row.index(1) for row in mul[1:]]
    neg = [row.index(0) for row in add]
    return add, mul, inv, neg


def check(polynomial):
    add, mul, inv, neg = field_tables(polynomial)
    q = len(add)
    squares = {mul[x][x] for x in range(1, q)}
    nonsquare = next(v for v in range(1, q) if v not in squares)

    def conjugacy_key(a, b, c, d):
        if not b and not c and a == d:
            return ('identity', 0)
        trace = add[a][d]
        tr2 = mul[trace][trace]
        if tr2 != 1:  # 4 = 1 in characteristic 3
            return ('semisimple', tr2)
        # Choose the SL representative of trace 2. For a suitable w, the
        # determinant of ((g-I)w,w) is -c or b and identifies the square class.
        parameter = neg[c] if c else b
        if trace != 2:
            parameter = neg[parameter]
        return ('unipotent', int(parameter in squares))

    def matrices(elements):
        for a in elements:
            if a:
                # One of g,-g from the double cover.
                if a > neg[a]:
                    continue
                for b in elements:
                    for c in elements:
                        d = mul[inv[a]][add[1][mul[b][c]]]
                        yield a, b, c, d
            else:
                for b in elements:
                    if b and b < neg[b]:
                        for d in elements:
                            yield 0, b, neg[inv[b]], d

    G = Counter()
    S, Nsign, B = Counter(), Counter(), Counter()
    for a, b, c, d in matrices(range(q)):
        key = conjugacy_key(a, b, c, d)
        G[key] += 1
        if not c:
            B[key] += 1
            if not b:
                S[key] += 1
                Nsign[key] += 1
        elif not a and not d:
            Nsign[key] -= 1
    A = [Counter(), Counter()]
    for a, b, c, d in matrices(range(3)):
        for table, ratio in zip(A, [1, nonsquare]):
            key = conjugacy_key(a, mul[b][ratio], mul[c][inv[ratio]], d)
            table[key] += -1 if key[0] == 'unipotent' else 2

    group_size = q * (q - 1) * (q + 1) // 2
    torus_size = (q - 1) // 2
    assert sum(G.values()) == group_size
    assert sum(S.values()) == torus_size
    assert sum(B.values()) == q * torus_size

    def induced(table, size, key):
        centralizer = group_size // G[key]
        return Fraction(centralizer * table[key], size)

    coefficient = 2 * q // 3
    for key in G:
        regular = group_size if key[0] == 'identity' else 0
        left = (1 + coefficient) * induced(S, torus_size, key) - regular
        right = (2 * induced(Nsign, 2 * torus_size, key)
                 + coefficient * induced(B, q * torus_size, key)
                 + sum(induced(table, 12, key) for table in A))
        assert left == right, (q, key, left, right)
    print(f'q={q}: {len(G)} conjugacy classes checked, C={1 + coefficient}.')


if __name__ == '__main__':
    for polynomial in ([1, 0, 1], [1, 2, 0, 1], [2, 1, 0, 0, 1]):
        check(polynomial)

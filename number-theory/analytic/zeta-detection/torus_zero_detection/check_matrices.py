#!/usr/bin/env python3
"""Verify permutation and induced-character identities in PSL(2,9) by enumeration.

Uses only Python's standard library. Field elements a+b*i, i*i=-1, are
encoded by a+3*b for 0 <= a,b < 3. Matrices differing by sign are identified.
"""
from itertools import product


def add(x, y):
    return (x % 3 + y % 3) % 3 + 3 * ((x // 3 + y // 3) % 3)


def mul(x, y):
    a, b, c, d = x % 3, x // 3, y % 3, y // 3
    return (a*c - b*d) % 3 + 3 * ((a*d + b*c) % 3)


NEG = [mul(2, x) for x in range(9)]


def projective(matrix):
    return min(matrix, tuple(NEG[x] for x in matrix))


def compose(left, right):
    a, b, c, d = left
    e, f, g, h = right
    return projective((add(mul(a,e), mul(b,g)), add(mul(a,f), mul(b,h)),
                       add(mul(c,e), mul(d,g)), add(mul(c,f), mul(d,h))))


def subgroup(generators, table, identity):
    elements = {identity}
    todo = [identity]
    while todo:
        x = todo.pop()
        for g in generators:
            y = table[x][g]
            if y not in elements:
                elements.add(y)
                todo.append(y)
    return frozenset(elements)


def check():
    mats = sorted({projective((a,b,c,d)) for a,b,c,d in product(range(9), repeat=4)
                   if add(mul(a,d), NEG[mul(b,c)]) == 1})
    size = len(mats)
    assert size == 360
    index = {matrix: i for i, matrix in enumerate(mats)}
    one = index[(1,0,0,1)]
    table = [[index[compose(x,y)] for y in mats] for x in mats]
    inv = [row.index(one) for row in table]

    def normalizer(h):
        return frozenset(g for g in range(size)
                         if all(table[table[g][x]][inv[g]] in h for x in h))

    cyclic = [subgroup((g,), table, one) for g in range(size)]
    order = [len(h) for h in cyclic]
    borel = frozenset(g for g in range(size) if mats[g][2] == 0)
    split = frozenset(g for g in borel if mats[g][1] == 0)
    nonsplit = cyclic[order.index(5)]
    ns, nt = normalizer(split), normalizer(nonsplit)
    assert tuple(map(len, (borel, split, ns, nonsplit, nt))) == (36, 4, 8, 5, 10)

    classes = []
    remaining = set(range(size))
    while remaining:
        g = min(remaining)
        c = frozenset(table[table[h][g]][inv[h]] for h in range(size))
        remaining.difference_update(c)
        classes.append(c)
    classes.sort(key=lambda c: (order[min(c)], min(c)))
    assert [order[min(c)] for c in classes] == [1,2,3,3,4,5,5]

    # <x,y | x^2=y^3=(xy)^3=1> is A4. Select subgroups containing
    # only one of the two order-three classes, one for each such class.
    a4 = []
    for c in classes:
        if order[min(c)] != 3:
            continue
        y = min(c)
        for x in range(size):
            if order[x] != 2 or order[table[x][y]] != 3:
                continue
            h = subgroup((x,y), table, one)
            if len(h) == 12 and len(h & c) == 8:
                a4.append(h)
                break
    assert len(a4) == 2
    klein = frozenset(g for g in a4[0] if order[g] in (1,2))
    assert len(klein) == 4 and all(table[x][y] in klein for x in klein for y in klein)

    def induced(h, c, weight=lambda g: 1):
        # Class formula: |C_G(g)| * sum_{x in H intersect cl(g)} weight(x) / |H|.
        numerator = (size // len(c)) * sum(weight(g) for g in h & c)
        value, remainder = divmod(numerator, len(h))
        assert remainder == 0
        return value

    print("PSL(2,9) from 360 projective matrices; all seven conjugacy classes")
    print("order  class-size   reg   pi_S   char3-LHS=RHS   fourth-power residuals (split,nonsplit)")
    for c in classes:
        reg = induced({one}, c)
        pi_s = induced(split, c)
        left = 7 * pi_s - reg
        sign = induced(ns, c, lambda x: 1 if x in split else -1)
        cubic = sum(induced(h, c, lambda x: -1 if order[x] == 3 else 2) for h in a4)
        right = 2 * sign + 6 * induced(borel, c) + cubic
        assert left == right
        residuals = [reg + 6 * induced(n, c) - 4 * induced(klein, c) - 3 * induced(t, c)
                     for t, n in ((split, ns), (nonsplit, nt))]
        assert residuals == [0, 0]
        print(f"{order[min(c)]:5} {len(c):11} {reg:5} {pi_s:6} {left:9}={right:<9}   {residuals}")


if __name__ == "__main__":
    check()

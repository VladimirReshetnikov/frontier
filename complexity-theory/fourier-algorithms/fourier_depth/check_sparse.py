#!/usr/bin/env python3
"""Exact finite checks of the matched-pair elimination for invertible matrices.

All arithmetic is in a prime field. Run with Python 3.9+ without -O.
A word acts in execution order. A monomial move (i,j,c) sets row i to
c times old row j. An addition (i,j,c) adds c times row j to row i.
Only the combinatorial elimination and the resulting matrix are tested.
"""
from itertools import product
from random import Random


def identity(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def invertible(a, p):
    """Independent Gaussian test, with no assumptions on sparsity."""
    b = [list(row) for row in a]
    n = len(b)
    for j in range(n):
        pivot = next((i for i in range(j, n) if b[i][j]), None)
        if pivot is None:
            return False
        b[j], b[pivot] = b[pivot], b[j]
        inv = pow(b[j][j], -1, p)
        for i in range(j + 1, n):
            if b[i][j]:
                factor = b[i][j] * inv % p
                b[i] = [(x - factor*y) % p for x, y in zip(b[i], b[j])]
    return True


def matching(a):
    """Augment along nonzero entries. Return the chosen column in each row."""
    # Keep the entire unit-diagonal enumeration in its original order.
    if all(row[i] for i, row in enumerate(a)):
        return list(range(len(a)))
    owner = {}

    def augment(i, seen):
        for j, value in enumerate(a[i]):
            if value and j not in seen:
                seen.add(j)
                if j not in owner or augment(owner[j], seen):
                    owner[j] = i
                    return True
        return False

    for i in range(len(a)):
        ok = augment(i, set())
        assert ok
    pi = [None] * len(a)
    for j, i in owner.items():
        pi[i] = j
    assert sorted(pi) == list(range(len(a)))
    return pi


def partial_matching(edges):
    """Disjoint endpoint pairs, with no zero coefficient."""
    assert all(c for _, _, c in edges)
    assert len({v for i, j, _ in edges for v in (i, j)}) == 2*len(edges)


def eliminate(a, labels, p, stats):
    n = len(a)
    if not n:
        return []
    assert len(labels) == n
    assert all(len(row) == n and 1 <= sum(map(bool, row)) <= 2 for row in a)
    stats["steps"] += 1

    pi = matching(a)
    diag = [a[i][pi[i]] for i in range(n)]
    b = [[a[i][j] * pow(diag[i], -1, p) % p for j in pi] for i in range(n)]
    assert all(b[i][i] == 1 for i in range(n))
    if pi != list(range(n)):
        stats["nonidentity"] += 1

    parent = [next((j for j, x in enumerate(row) if x and j != i), None)
              for i, row in enumerate(b)]
    incoming = [set() for _ in range(n)]
    for i, j in enumerate(parent):
        if j is not None:
            incoming[j].add(i)
    eligible = {i for i in range(n) if len(incoming[i]) <= 1}
    assert 2*len(eligible) >= n
    live = eligible.copy()
    independent = []
    while live:
        i = min(live)
        independent.append(i)
        neighbors = (incoming[i] | {parent[i]}) & live
        assert len(neighbors) <= 2
        live -= neighbors | {i}
    assert 3*len(independent) >= len(eligible)
    assert 6*len(independent) >= n
    assert all(parent[i] not in independent for i in independent)

    groups = {}
    pivots = []
    for i in independent:
        j = parent[i]
        if j is None:
            pivots.append(i)
        else:
            groups.setdefault(j, []).append(i)

    # B' = E B. Cancel the common parent in the first sibling only.
    # For reconstruction the final addition layer is E^{-1}.
    undo = []
    for j, kids in groups.items():
        pivots.extend(kids[::2])
        for i, h in zip(kids[::2], kids[1::2]):
            c = b[i][j] * pow(b[h][j], -1, p) % p
            b[i] = [(x - c*y) % p for x, y in zip(b[i], b[h])]
            assert b[i][j] == 0 and b[i][h] == -c % p
            undo.append((i, h, c))
        if len(kids) >= 3 and len(kids) % 2:
            stats["odd_groups"] += 1
    partial_matching(undo)
    stats["paired"] += len(undo)
    assert 2*len(pivots) >= len(independent)
    assert 12*len(pivots) >= n
    rest = sorted(set(range(n)) - set(pivots))
    assert 12*len(rest) <= 11*n
    assert all(b[i][j] == int(i == j) for i in pivots for j in pivots)

    # In the pivot/rest order B' = [I 0; V I] diag(I,S) [I U; 0 I].
    u = [(i, j, b[i][j]) for i in pivots for j in rest if b[i][j]]
    v = [(i, j, b[i][j]) for i in rest for j in pivots if b[i][j]]
    partial_matching(u)
    partial_matching(v)
    pos = {j: k for k, j in enumerate(rest)}
    s = [[b[i][j] for j in rest] for i in rest]
    by_pivot = {i: (j, z) for i, j, z in u}
    for i, h, x in v:
        if h in by_pivot:
            j, y = by_pivot[h]
            s[pos[i]][pos[j]] = (s[pos[i]][pos[j]] - x*y) % p
    assert all(sum(map(bool, row)) <= 2 for row in s)
    assert invertible(s, p)

    def layer(triples):
        return ("add", [(labels[i], labels[j], c) for i, j, c in triples])

    perm = ("mono", [(labels[i], labels[j], 1) for i, j in enumerate(pi)])
    scale = ("mono", [(labels[i], labels[i], c) for i, c in enumerate(diag)])
    middle = eliminate(s, [labels[i] for i in rest], p, stats)
    return [perm, layer(u)] + middle + [layer(v), layer(undo), scale]


def apply(a, word, p, inverse=False):
    """Act on all basis columns at once, independently of Schur elimination."""
    b = [list(row) for row in a]
    for kind, moves in (reversed(word) if inverse else word):
        if kind == "mono":
            assert len({i for i, _, _ in moves}) == len(moves)
            assert {i for i, _, _ in moves} == {j for _, j, _ in moves}
            old = b[:]
            for i, j, c in moves:
                if inverse:
                    i, j, c = j, i, pow(c, -1, p)
                b[i] = [c*x % p for x in old[j]]
        else:
            assert kind == "add"
            partial_matching(moves)
            for i, j, c in moves:
                if inverse:
                    c = -c
                b[i] = [(x + c*y) % p for x, y in zip(b[i], b[j])]
    return b


def check(a, p, stats):
    if not invertible(a, p):
        return 0
    n = len(a)
    word = eliminate(a, list(range(n)), p, stats)
    eye = identity(n)
    assert apply(eye, word, p) == [list(row) for row in a], (p, a)
    assert apply(a, word, p, inverse=True) == eye, (p, a)
    return 1


def exhaustive(n, p, normalized, stats):
    if normalized:
        choices = []
        for i in range(n):
            rows = [identity(n)[i]]
            for j in range(n):
                if j != i:
                    for c in range(1, p):
                        row = rows[0][:]
                        row[j] = c
                        rows.append(row)
            choices.append(rows)
    else:
        rows = [row for row in product(range(p), repeat=n)
                if sum(map(bool, row)) <= 2]
        choices = [rows]*n
    total = ok = 0
    for a in product(*choices):
        total += 1
        ok += check(a, p, stats)
    kind = "unit diagonal" if normalized else "all row-two"
    print(f"{kind:14}  F_{p}, n={n}   invertible {ok:6} / {total:6}")
    return total, ok


def main():
    stats = dict(steps=0, paired=0, odd_groups=0, nonidentity=0)
    for normalized, cases in (
        (False, [(4, 2), (3, 3), (2, 5), (2, 7)]),
        (True, [(5, 2), (4, 3), (4, 5), (3, 7)]),
    ):
        results = [exhaustive(n, p, normalized, stats) for n, p in cases]
        print("Subtotal, invertible / examined:",
              sum(x[1] for x in results), "/", sum(x[0] for x in results))

    # Include very large sibling groups, directed cycles, and random relabeling.
    rng = Random(20261214)
    accepted = 0
    for case in range(300):
        p = rng.choice((2, 3, 5, 7, 101))
        n = rng.randrange(5, 65)
        while True:
            a = identity(n)
            for i in range(n):
                j = 0 if case % 3 == 0 else rng.randrange(n)
                if i != j:
                    a[i][j] = rng.randrange(1, p)
                a[i][i] = rng.randrange(1, p)
            rng.shuffle(a)
            if check(a, p, stats):
                accepted += 1
                break
    assert all(stats.values())
    print("Additional invertible examples:", accepted)
    print("Elimination totals:", stats)
    print("PASS  matching, independent set, sibling pairs, U and V, "
          "Schur sparsity and rank, forward and inverse words")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable the checks.")
    main()

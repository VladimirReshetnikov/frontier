#!/usr/bin/env python3
"""Local tests for Sections 5 and 6, using only Python 3.9+.

A diagram is a frozenset of edges between signed labels 1,...,n,-1,...,-n.
The tests cover n=1 exhaustively, every idempotent nested under the identity
at n=2, and seeded examples for n=2,3,4. They check local inequalities,
not the global hypothesis about accepting runs.
"""
from collections import Counter
from functools import lru_cache
from heapq import heappop, heappush
from itertools import product, combinations
from random import Random

counts = Counter()
rng = Random(20261216)


def powerset(a):
    for k in range(len(a) + 1):
        for x in combinations(a, k):
            yield frozenset(x)


def closure(edges):
    result = set(edges) | {(i, i) for i in labels}
    for x in labels:
        left = [a for a, b in result if b == x]
        right = [b for a, b in result if a == x]
        result.update(product(left, right))
    return frozenset(result)


def then(a, b):
    return frozenset((i, k) for i, j in a for x, k in b if j == x)


def through(d):
    return frozenset((i, j) for i, j in d if i * j > 0)


def step(blocks, position, x):
    for i, y in blocks[position]:
        if i == x:
            yield position + (1 if y > 0 else -1), y


@lru_cache(maxsize=50000)
def mul(a, b):
    """Follow the actual edges to first exit, independently of the K formulas."""
    edges = set()
    for x in labels:
        stack, seen = [(0 if x > 0 else 1, x)], set()
        while stack:
            j, y = stack.pop()
            if j not in (0, 1):
                edges.add((x, y))
            elif (j, y) not in seen:
                seen.add((j, y))
                stack.extend(step((a, b), j, y))
    return frozenset(edges)


def sandwich(u, a, v):
    return mul(mul(u, a), v)


def interface(e, a):
    k = frozenset((x, y) for x, y in closure(e - through(e)) if x * y > 0)
    return then(then(k, through(a)), k)


class Reference:
    """Classes are identified by a signed representative. Groups use their minimum."""

    def __init__(self, e):
        assert mul(e, e) == e
        self.e = e
        r = closure(e - through(e))
        self.k = frozenset((x, y) for x, y in r if x * y > 0)
        p = interface(e, e)
        assert then(p, p) == p
        self.owner = {x: min(y for y in labels if (x, y) in p and (y, x) in p)
                      for x in labels if (x, x) in p}
        self.classes = set(self.owner.values())
        self.group = {}
        for c in self.classes:
            partners = [d for d in self.classes
                        if c * d < 0 and (c, d) in r and (d, c) in r]
            assert len(partners) <= 1
            self.group[c] = min([c] + partners)
        self.groups = set(self.group.values())
        for x, y in product(self.owner, repeat=2):
            if x * y < 0:
                joint = self.group[self.owner[x]] == self.group[self.owner[y]]
                assert joint == ((x, y) in r and (y, x) in r)

        a = then(through(e), self.k)
        b = then(self.k, through(e))
        self.rectangles = {}
        for x, c in self.owner.items():
            left = {i for i, j in a if j == x}
            right = {j for i, j in b if i == x}
            assert self.rectangles.setdefault(c, (left, right)) == (left, right)
        for c, d in product(self.classes, repeat=2):
            if self.group[c] == self.group[d]:
                assert set(product(self.rectangles[c][0], self.rectangles[d][1])) <= e
        self.cover = {}
        for i, j in through(e):
            self.cover[i, j] = min(c for c, (a, b) in self.rectangles.items()
                                   if i in a and j in b)

    def missing(self, a):
        u = interface(self.e, a)
        lost = {c for c in self.classes if (c, c) not in u}
        for x, c in self.owner.items():
            assert ((x, x) in u) == (c not in lost)
        for c in self.classes - lost:
            assert set(product(*self.rectangles[c])) <= a
        return lost

    def grouped(self, signed):
        return {self.group[c] for c in signed}

    def potential(self, active):
        return len(active) + len(self.grouped(active))


@lru_cache(maxsize=8000)
def reference(e):
    return Reference(e)


def shortest(old, new, x):
    """Dijkstra search through d,e,d, charging only crossings of e."""
    blocks = (new.e, old.e, new.e)
    start, end = (0, 3) if x > 0 else (2, -1)
    queue, done = [], set()
    for i, y in new.k:
        if i == x:
            heappush(queue, (0, start, y, ()))
    while queue:
        length, j, y, path = heappop(queue)
        if (j, y) in done:
            continue
        done.add((j, y))
        if not 0 <= j < 3:
            if j == end and (y, x) in new.k:
                return path
            continue
        for t, z in step(blocks, j, y):
            hit = (old.cover[y, z],) if j == 1 and y * z > 0 else ()
            heappush(queue, (length + len(hit), t, z, path + hit))
    raise AssertionError("no recurrence")


def chain(e, d):
    """Try every possible protected subset for this one nested step."""
    assert mul(e, d) == mul(d, e) == d
    old, new = reference(e), reference(d)
    lost = old.missing(d)
    price = len(old.grouped(lost))
    receivers = {}
    touched = {}
    for x in new.classes:
        path = shortest(old, new, x)
        counts['routes'] += 1
        counts['crossings=' + str(len(path))] += 1
        assert len(path) % 2 and len(set(path)) == len(path)
        assert all((c * x > 0) == (i % 2 == 0) for i, c in enumerate(path))
        if len(path) == 1:
            assert path[0] not in lost
        for c in path:
            assert receivers.setdefault(old.group[c], new.group[x]) == new.group[x]
        touched[x] = set(path)

    eligible = [x for x, c in old.owner.items() if c not in lost]
    for protected in powerset(eligible):
        active = old.classes - {old.owner[x] for x in protected}
        after = new.classes - {new.owner[x] for x in protected}
        assert old.potential(active) - new.potential(after) >= price
        for x in after:
            hits = touched[x]
            assert {c for c in hits if x * c > 0} <= active
            # An unpaired new class satisfies the local three-for-one rule.
            if list(new.group.values()).count(new.group[x]) == 1:
                assert hits <= active
                assert sum(1 if c in lost else 3 for c in hits) >= 3
        counts['protections'] += 1
    counts['steps'] += 1
    counts['paired steps'] += len(old.groups) < len(old.classes)


def transport(e, u, v, replacements):
    """Test joint transport by unioning every eligible image loss for each J."""
    d = sandwich(u, e, v)
    old, new = reference(e), reference(d)
    cases = []
    for w in replacements:
        a = sandwich(u, w, v)
        if sandwich(d, a, d) != a:
            continue
        cases.append((old.grouped(old.missing(w)), new.grouped(new.missing(a))))
        counts['replacements'] += 1
    for j in powerset(old.groups):
        union = set().union(*(out for before, out in cases if before <= j))
        assert len(union) <= len(j)
        counts['budgets'] += 1
    counts['contexts'] += 1


def power(a):
    """Return the first idempotent power and its preceding power."""
    previous, current = identity, a
    while mul(current, current) != current:
        previous, current = current, mul(current, a)
    return current, previous


def random_diagram():
    p = rng.choice((0.1, 0.2, 0.4, 0.7))
    return frozenset(pair for pair in product(labels, repeat=2) if rng.random() < p)


def run(n):
    global labels, identity
    labels = tuple(j for i in range(1, n + 1) for j in (i, -i))
    identity = frozenset((x, x) for x in labels)
    counts.clear()
    reference.cache_clear()
    mul.cache_clear()
    if n == 1:
        diagrams = list(powerset(list(product(labels, repeat=2))))
        for e in diagrams:
            if mul(e, e) != e:
                continue
            corner = {sandwich(e, w, e) for w in diagrams}
            for d in corner:
                if mul(d, d) == d:
                    chain(e, d)
            for u, v in product(diagrams, repeat=2):
                d = sandwich(u, e, v)
                if mul(d, d) == d:
                    transport(e, u, v, corner)
    else:
        if n == 2:
            # Exhaust all 2^16 diagrams for the particular old reference I.
            # Every idempotent is nested under I.
            for d in powerset(list(product(labels, repeat=2))):
                if mul(d, d) == d:
                    chain(identity, d)
            print('  n=2, exhaustive identity reference:', dict(sorted(counts.items())))
            counts.clear()
            reference.cache_clear()
            mul.cache_clear()
        # Force at least one shortest traversal requiring three crossings.
        chain(identity, frozenset({(1, 2), (2, -1), (-1, 1)}))
        assert counts['crossings=3']
        for i in range(200):
            e = identity if i % 4 == 0 else power(random_diagram())[0]
            tiny = {e}
            for _ in range(10):
                tiny.add(sandwich(e, random_diagram(), e))
            d = power(sandwich(e, random_diagram(), e))[0]
            chain(e, d)
            transport(e, d, d, tiny)
            u, v = random_diagram(), random_diagram()
            _, before = power(sandwich(u, e, v))
            transport(e, mul(before, u), v, tiny)
    print(f'n={n}', dict(sorted(counts.items())))


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Please run without -O or -OO.')
    for size in (1, 2, 3, 4):
        run(size)
    print('All local path tests passed.')

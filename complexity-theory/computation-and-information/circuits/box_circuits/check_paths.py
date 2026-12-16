#!/usr/bin/env python3
"""Finite checks for the tree-to-shear reduction.  Python 3, no dependencies.

Run "python3 check_paths.py" to reproduce the checks.  The tree pairs are
ordered.  The one-vertex case is the empty linear map.  Matrices use child
order 1,...,v-1, with 0 as the omitted coordinate in the potential space.
These are checks of the finite identities, not the circuit lower bound.
"""
from itertools import product
from operator import mul
from random import Random


def decode(v, word):
    """Decode a Prüfer word and return undirected adjacency sets."""
    adj = [set() for _ in range(v)]
    deg = [1] * v
    for a in word:
        deg[a] += 1
    for a in word:
        leaf = deg.index(1)
        adj[a].add(leaf)
        adj[leaf].add(a)
        deg[leaf] -= 1
        deg[a] -= 1
    if v >= 2:
        i, j = [i for i in range(v) if deg[i]]
        adj[i].add(j)
        adj[j].add(i)
    return adj


def identity(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def times(a, b, p):
    bt = list(zip(*b))
    return [[sum(map(mul, row, col)) % p for col in bt] for row in a]


class Tree:
    def __init__(self, adj):
        self.adj = adj
        self.v = v = len(adj)
        self.delta = max(map(len, adj))
        parent = self.parent = [None] * v
        order = [0]
        for x in order:
            for y in sorted(adj[x]):
                if y != parent[x]:
                    parent[y] = x
                    order.append(y)
        assert sorted(order) == list(range(v))
        # Difference and inverse (edge sums along the path from the root).
        self.diff = identity(v - 1)
        self.integrate = identity(v - 1)
        for x in order[1:]:
            a = parent[x]
            if a:
                self.diff[x-1][a-1] = -1
                self.integrate[x-1] = self.integrate[a-1][:]
                self.integrate[x-1][x-1] = 1
        assert times(self.diff, self.integrate, 3) == identity(v - 1)


def all_trees(v):
    return [Tree(decode(v, w)) for w in product(range(v), repeat=max(0, v-2))]


def select(s, t):
    """Choose a separated family of target edges absent from the source."""
    d = s.delta
    candidates = [u for u in range(1, t.v) if t.parent[u] not in s.adj[u]]
    m = len(candidates)
    bad = {u for u in range(t.v) if len(t.adj[u] - s.adj[u]) > 4*d}
    live = {u for u in candidates if not s.adj[u] & bad}
    assert 2*len(live) >= m
    closed = [a | {u} for u, a in enumerate(s.adj)]
    conflict = {u: {w for w in live if w != u and
                    (closed[u] & closed[w] or t.parent[u] in closed[w]
                     or t.parent[w] in closed[u])} for u in live}
    chosen = []
    c = d*d + d + 2
    while live:
        u = min(live, key=lambda x: (len(conflict[x] & live), x))
        assert len(conflict[u] & live) <= 2*c
        chosen.append(u)
        live -= conflict[u] | {u}
    assert len(chosen)*2*(2*c+1) >= m
    return chosen, m, len(candidates) - len(conflict)


def colour(h, k):
    """Split H into at most Delta(H) weighted partial permutations.

    With colours a missing at a row and b missing at a column, switch
    a,b on the alternating path from the row.  It cannot hit that column:
    it would arrive there on a b-edge by bipartiteness.  Thus b is free
    at both endpoints after the switch.
    """
    n = len(h)
    rows = [sum(bool(z) for z in r) for r in h]
    cols = [sum(bool(z) for z in c) for c in zip(*h)]
    degree = max(rows + cols + [0])
    palette = set(range(degree))
    used = [{} for _ in range(n+k)]
    for i, row in enumerate(h):
        for j, z in enumerate(row):
            if not z:
                continue
            y = n+j
            a = min(palette - used[i].keys())
            b = min(palette - used[y].keys())
            if a != b:
                x, cur = i, b
                path = []
                while cur in used[x]:
                    w = used[x][cur]
                    assert w != y
                    path.append((x, w, cur))
                    x, cur = w, a+b-cur
                for x, w, col in path:
                    del used[x][col], used[w][col]
                for x, w, col in path:
                    used[x][a+b-col] = w
                    used[w][a+b-col] = x
            assert b not in used[i] and b not in used[y]
            used[i][b], used[y][b] = y, i
    parts = [[] for _ in palette]
    for i in range(n):
        for col, y in used[i].items():
            assert used[y][col] == i
            parts[col].append((i, y-n, h[i][y-n]))
    rebuilt = [[0]*k for _ in range(n)]
    for part in parts:
        assert len({i for i, _, _ in part}) == len(part)
        assert len({j for _, j, _ in part}) == len(part)
        for i, j, z in part:
            rebuilt[i][j] = z
    assert rebuilt == h
    return parts


def check(s, t):
    n = s.v - 1
    assert t.v == s.v
    centres, m, discarded = select(s, t)
    k = len(centres)
    if not k:
        assert m == 0 and s.adj == t.adj
        return 0, 0, 0
    irows = [u-1 for u in centres]
    jrows = sorted(set(range(n)) - set(irows))
    assert k <= len(jrows)
    active = [x in centres or s.parent[x] in centres for x in range(1, n+1)]
    # X has columns -1_{N_S(u)}, after subtracting the value at 0.
    x = [[int(0 in s.adj[u])-int(v in s.adj[u]) for u in centres]
         for v in range(1, n+1)]
    for p in (2, 3):
        a = times(t.diff, s.integrate, p)
        inv = times(s.diff, t.integrate, p)
        assert times(a, inv, p) == identity(n)
        dsx = [row if bit else [0]*k
               for bit, row in zip(active, times(s.diff, x, p))]
        assert dsx == [[row[u-1] % p for u in centres] for row in s.diff]
        tx = times(t.diff, x, p)
        assert all(not any(tx[i]) for i in irows)
        h = [tx[j] for j in jrows]
        assert all(sum(map(bool, r)) <= 2 for r in h)
        assert all(sum(map(bool, c)) <= 5*s.delta**2 for c in zip(*h))
        ad = [[z if bit else 0 for z, bit in zip(row, active)] for row in a]
        conjugate = times(ad, inv, p)
        b = [[conjugate[i][j] for j in jrows] for i in irows]
        assert times(b, h, p) == identity(k)
        parts = colour(h, k)
        assert len(parts) <= max(2, 5*s.delta**2)
        # Extend the k columns into the first k positions of J. Each
        # factor acts on the left of the running product by row additions.
        # Its off-diagonal block is B times a weighted partial permutation.
        result = identity(n)
        for part in parts:
            for source, dest, weight in part:
                for r, i in enumerate(irows):
                    factor = b[r][source]*weight % p
                    if factor:
                        result[i] = [(z+factor*w) % p
                                     for z, w in zip(result[i], result[jrows[dest]])]
        target = identity(n)
        for i, j in zip(irows, jrows):
            target[i][j] = 1
        assert result == target
    return k, discarded, len(parts)


def run(label, pairs):
    count = nonempty = multiple = discarded = largest = most = 0
    for s, t in pairs:
        k, lost, parts = check(s, t)
        count += 1
        nonempty += k > 0
        multiple += k > 1
        discarded += lost
        largest = max(largest, k)
        most = max(most, parts)
    print(f"{label:>12} {count:>8} {nonempty:>8} {multiple:>8} "
          f"{discarded:>9} {largest:>6} {most:>7}")
    return count, multiple, discarded


def examples():
    rng = Random(37904)
    for v in (12, 24, 40):
        path = Tree(decode(v, range(1, v-1)))
        star = Tree(decode(v, [v//2]*(v-2)))
        yield path, star
        # Move the neighbours of a high-degree hub to nonlocal parents.
        # This forces the high-neighbour filter to discard candidates.
        shifted = [set(r) for r in star.adj]
        for x in (v//2-1, v//2+1):
            shifted[v//2].remove(x)
            shifted[x] = {0}
            shifted[0].add(x)
        yield path, Tree(shifted)
        for _ in range(12):
            t = Tree(decode(v, [rng.randrange(v) for _ in range(v-2)]))
            s = Tree(decode(v, [rng.randrange(v) for _ in range(v-2)]))
            yield s, t
            yield path, t


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so that assertions are enabled.")
    print("Ordered tree pairs, with nontrivial identities checked over F2 and F3")
    print("    vertices    pairs      k>0      k>1 discarded  max k colours")
    total = 0
    for v in range(1, 6):
        trees = all_trees(v)
        total += run(str(v), product(trees, repeat=2))[0]
    extra, multi, discarded = run("12,24,40", examples())
    assert multi and discarded
    print(f"PASS  {total} exhaustive pairs and {extra} additional pairs")

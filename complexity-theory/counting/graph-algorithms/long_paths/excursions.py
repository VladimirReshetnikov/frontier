"""Direct tiny model of the two linear-algebra steps in a length layer."""
from itertools import combinations
from collections import defaultdict
from functools import lru_cache


def mul(x, y):
    z = 0
    while y:
        if y & 1:
            z ^= x
        y >>= 1
        x <<= 1
        if x & 16:
            x ^= 0b10011  # z^4+z+1
    return z


T = [[mul(x, y) for y in range(16)] for x in range(16)]
INV = [None]+[T[x].index(1) for x in range(1, 16)]


@lru_cache(maxsize=None)
def wedge(vertices, k):
    # Sparse Pluecker coordinates, indexed by subsets of basis vectors.
    row = {0: 1}
    for x in vertices:
        assert 0 <= x < 16
        b = defaultdict(int)
        power = 1
        for i in range(k):
            for mask, v in row.items():
                if not mask >> i & 1:
                    b[mask | (1 << i)] ^= T[v][power]
            power = T[power][x]
        row = {m: v for m, v in b.items() if v}
    return tuple(sorted(row.items()))


def greedy(rows):
    pivots = {}
    for obj, row in rows:
        while row:
            p = max(row)
            if p not in pivots:
                inv = INV[row[p]]
                pivots[p] = {i: T[inv][z] for i, z in row.items()}
                yield obj
                break
            a = row[p]
            for i, z in pivots[p].items():
                row[i] = row.get(i, 0) ^ T[a][z]
                if row[i] == 0:
                    del row[i]


def cuts(theta, pairs):
    index = {v: i for i, v in enumerate(sorted(theta))}
    for c in range(1 << (len(index)-1)):
        if all(((c >> index[x]) ^ (c >> index[y])) & 1 == 0 for x, y in pairs):
            yield c


def build(g, core, k, j, r, d):
    n = len(g)
    assert n <= 16 and 1 <= j < k <= 16
    edges = [(v, w) for v in range(n) for w in g[v] if v < w]
    edge = {e: 1 << (len(edges)-1-i) for i, e in enumerate(edges)}

    def bits(p):
        return sum(edge[min(x, y), max(x, y)] for x, y in zip(p, p[1:]))

    front = [(a,) for a in sorted(core)]
    for step in range(1, j+1):
        groups = defaultdict(list)
        for p in front:
            for v in g[p[-1]]:
                if v in p or (v in core) != (step == j):
                    continue
                if step == j and p[0] > v:
                    continue
                groups[p[0], v].append(p+(v,))
        front = []
        for ps in groups.values():
            front.extend(greedy((p, dict(wedge(tuple(sorted(p[1:-1])), k)))
                                for p in sorted(ps, key=bits)))

    groups = defaultdict(list)
    for size in range(1, min(r, (k-1)//j)+1):
        for cand in combinations(front, size):
            internal = sorted(v for p in cand for v in p[1:-1])
            if len(set(internal)) < len(internal):
                continue
            ends = [(p[0], p[-1]) for p in cand]
            profile = tuple(sorted(v for pair in ends for v in pair))
            if any(profile.count(x) > 2 for x in set(profile)):
                continue
            union = sum(bits(p) for p in cand)
            w = wedge(tuple(internal), k)
            row = {(mask, c): f for c in cuts(set(profile), ends) for mask, f in w}
            groups[profile].append((union, row))
    family = {0}
    for group in groups.values():
        family.update(greedy(sorted(group, key=lambda z: z[0])))
    hosts = set()
    for m in family:
        parts = [e for e in edge.values() if m & e]
        for i in range(min(r, len(parts)+1)):
            for subset in combinations(parts, i):
                seed = sum(subset)
                filtered = [z for z in family if seed & z == seed]
                host = sum(e for e in edge.values()
                           if d*sum(bool(z & e) for z in filtered) >= len(filtered))
                hosts.add(host)
    return family, hosts, bits

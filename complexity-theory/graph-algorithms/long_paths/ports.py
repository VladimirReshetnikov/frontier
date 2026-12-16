"""Exact cancellation on two matchings, and a small clustered search."""
from itertools import product, combinations
from math import comb
from collections import defaultdict


def matchings(vertices):
    if not vertices:
        yield ()
        return
    a = vertices[0]
    for j, b in enumerate(vertices[1:], 1):
        for m in matchings(vertices[1:j]+vertices[j+1:]):
            yield ((a, b),)+m


def sign(seq):
    n = sum(a > b for a, b in combinations(seq, 2))
    return (-1)**n


def local_sign(arrows, order):
    return sign([order[y] for x, y in sorted(arrows, key=lambda xy: order[xy[0]])])


def partner(pairs):
    d = {u: v for a, b in pairs for u, v in [(a, b), (b, a)]}
    assert len(d) == 2*len(pairs)
    return d


def components(a, b):
    left, right = partner(a), partner(b)
    rest = set(left)
    groups = []
    while rest:
        x = min(rest)
        part = []
        while x in rest:
            part.append((x, left[x]))
            rest.remove(x)
            rest.remove(left[x])
            x = right[left[x]]
        groups.append(part)
    return groups


def shuffle_parity(counts):
    """Inversions when going from cluster-major to bin-major order."""
    return sum(m*n for (i, j), m in counts.items()
               for (h, l), n in counts.items() if i < h and j > l) % 2


def local_filter(a, b, cluster, bucket, *, check=False):
    # Port a[0][0] belongs to the distinguished link, at its tail.
    # Generate admissible orientations and marks componentwise to save time.
    cycles = components(a, b)
    root = a[0][0]
    assert set(partner(a)) == set(partner(b)) == set(cluster) == set(bucket)
    assert all(cluster[x] == cluster[y] for x, y in a)
    assert all(bucket[x] == bucket[y] for x, y in b)
    right = partner(b)
    lo = {x: (cluster[x], bucket[x], x) for x in cluster}
    ro = {x: (bucket[x], cluster[x], x) for x in cluster}
    total = 0
    choices = []
    for cyc in cycles:
        fwd = tuple(cyc)
        rev = tuple((y, x) for x, y in cyc)
        if any(root in pair for pair in cyc):
            unique = fwd if any(root == u for u, v in fwd) else rev
            choices.append([(unique, False)])
        else:
            choices.append(list(product((fwd, rev), (False, True))))
    for opt in product(*choices):
        la, rb = defaultdict(list), defaultdict(list)
        ins, outs = defaultdict(int), defaultdict(int)
        for cyc, blue in opt:
            if not blue:
                continue
            for u, v in cyc:
                la[cluster[u]].append((u, v))
                rb[bucket[v]].append((v, right[v]))
                ins[cluster[u], bucket[u]] += 1
                outs[cluster[v], bucket[v]] += 1
        term = (-1)**(sum(ins.values())+shuffle_parity(ins)+shuffle_parity(outs))
        for g in la.values():
            term *= local_sign(g, lo)
        for g in rb.values():
            term *= local_sign(g, ro)
        if check:
            assert term == (-1)**sum(mark for cyc, mark in opt)
        total += term
    return total


def unrank(n, a, r):
    if not 0 <= r < comb(n, a):
        raise ValueError("unused code")
    ans = []
    for x in range(n):
        if a == 0:
            break
        block = comb(n-x-1, a-1)
        if r < block:
            ans.append(x)
            a -= 1
        else:
            r -= block
    return tuple(ans)


def cut_vector(pairs):
    """A bit vector of cuts of the endpoint set respected by this matching."""
    if not pairs:
        return 1
    e = sorted(partner(pairs))
    pos = {x: i for i, x in enumerate(e)}
    return sum(1 << mask for mask in range(1 << (len(e)-1))
               if all(((mask >> pos[x]) ^ (mask >> pos[y])) & 1 == 0 for x, y in pairs))


def match_of_forest(edges):
    # All vertices are interfaces in this tiny model. The pairing is between
    # degree-one vertices, and saturated vertices appear only in the degrees.
    adj = defaultdict(list)
    for u, v in edges:
        adj[u].append(v)
        adj[v].append(u)
    if any(len(row) > 2 for row in adj.values()):
        return None
    seen = set()
    pairs = []
    for start, row in sorted(adj.items()):
        if len(row) != 1 or start in seen:
            continue
        x, prev = start, None
        while True:
            seen.add(x)
            follow = [v for v in adj[x] if v != prev]
            if not follow:
                break
            prev, x = x, follow[0]
        pairs.append((start, x))
    if len(seen) != len(adj):
        return None
    return tuple(sorted((v, len(row)) for v, row in adj.items())), tuple(pairs)


def reduce_cluster(edges, ids):
    basis = defaultdict(dict)
    rows = []
    for mask in sorted(range(1 << len(ids)),
                       key=lambda m: tuple((m >> i) & 1 for i in range(len(ids)))):
        used = tuple(ids[i] for i in range(len(ids)) if mask >> i & 1)
        local = match_of_forest([edges[i] for i in used])
        if local is None:
            continue
        deg, pairs = local
        vector = cut_vector(pairs)
        pivots = basis[deg, len(used)]
        while vector:
            p = vector.bit_length()-1
            if p not in pivots:
                pivots[p] = vector
                rows.append((used, deg, pairs))
                break
            vector ^= pivots[p]
    return rows


def clustered(edges, groups, s, t, n, bins):
    """Exhaustively join reduced lists and return the earliest path at each length."""
    assert sorted(sum(groups, [])) == list(range(len(edges)))
    rows = [reduce_cluster(edges, g) for g in groups]
    answer = {}
    for chosen in product(*rows):
        deg = [0]*n
        deg[s] = deg[t] = 1
        for _, ds, _ in chosen:
            for v, d in ds:
                deg[v] += d
        if any(d not in (0, 2) for d in deg):
            continue
        a = [((0, s), (0, t))]
        for i, (_, _, pairs) in enumerate(chosen, 1):
            a.extend(((i, u), (i, v)) for u, v in pairs)
        ports = partner(a)
        c = {p: p[0] for p in ports}
        d = {p: bins[p[1]] for p in ports}
        b = [tuple(sorted(p for p in ports if p[1] == v)) for v in range(n)]
        b = [pair for pair in b if pair]
        value = local_filter(a, b, c, d, check=True)
        assert value in (0, 1)
        if value:
            used = {e for ids, _, _ in chosen for e in ids}
            pattern = tuple(int(i in used) for i in range(len(edges)))
            answer[len(used)] = min(pattern, answer.get(len(used), pattern))
    return answer

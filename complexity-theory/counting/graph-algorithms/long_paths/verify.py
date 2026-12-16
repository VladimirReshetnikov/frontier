"""Deterministic finite checks. Run without -O; no third-party packages."""
from collections import Counter
from itertools import combinations
from math import comb
from random import Random

from detour import graph, paths, distances, detour, verify_witness
from ports import local_filter, components, matchings, clustered, unrank
from excursions import build

assert __debug__


def test_ports():
    rng = Random(917)
    total = nonzero = 0
    for m in range(1, 5):
        all_m = list(matchings(tuple(range(2*m))))
        for a in all_m:
            for b in all_m:
                for trial in range(2):
                    cols = {p: (i if not trial else rng.randrange(3))
                            for i, pair in enumerate(a) for p in pair[:1]}
                    rows = {p: (i if not trial else rng.randrange(3))
                            for i, pair in enumerate(b) for p in pair[:1]}
                    c = {v: cols[x] for x, y in a for v in (x, y)}
                    d = {v: rows[x] for x, y in b for v in (x, y)}
                    z = local_filter(a, b, c, d, check=True)
                    assert z == (len(components(a, b)) == 1)
                    nonzero += z
                    total += 1
    print("signed matching evaluations", total, "connected", nonzero)
    count = 0
    for n in range(14):
        for a in range(n+1):
            for r, sub in enumerate(combinations(range(n), a)):
                assert unrank(n, a, r) == sub
                count += 1
            try:
                unrank(n, a, comb(n, a))
            except ValueError:
                pass
            else:
                raise AssertionError
    print("subset codes", count, "all next ranks rejected")


def test_graphs():
    n = 5
    all_e = list(combinations(range(n), 2))
    rng = Random(718)
    counts = Counter()
    instances = 0
    for mask in range(1 << len(all_e)):
        edges = [e for i, e in enumerate(all_e) if (mask >> i) & 1]
        g = graph(n, edges)
        for s, t in all_e:
            expected = {}
            for p in paths(g, s, t):
                used = {tuple(sorted(x)) for x in zip(p, p[1:])}
                pattern = tuple(int(e in used) for e in edges)
                expected[len(used)] = min(pattern, expected.get(len(used), pattern))
            groups = [[], [], []]
            for i in range(len(edges)):
                groups[rng.randrange(3)].append(i)
            if (s, t) == (0, 4) and mask % 2 == 0:
                groups = [list(range(len(edges)))]
            result = clustered(edges, groups, s, t, n, [rng.randrange(3) for _ in g])
            assert result == expected, (edges, s, t, result, expected)
            instances += 1
            for k in range(1, 4):
                p, stage = detour(g, s, t, k)
                good = bool(expected) and max(expected)-min(expected) >= k
                assert bool(p) == good and (not p or verify_witness(g, s, t, k, p))
                counts[stage] += 1
    print("clustered searches on all labelled 5-vertex graphs and terminal pairs", instances)
    print("detour on the same graphs", sum(counts.values()), dict(sorted(counts.items())))


def test_layers():
    rng = Random(723)
    calls = patterns = 0
    for _ in range(190):
        n = rng.randint(6, 9)
        edges = [e for e in combinations(range(n), 2) if rng.random() < 0.48]
        g = graph(n, edges)
        core = set(rng.sample(range(1, n-1), rng.randint(2, min(n-2, 5))))
        s, t = 0, n-1
        first = {}
        for p in paths(g, s, t):
            pairs = {tuple(sorted(e)) for e in zip(p, p[1:])}
            key = tuple(int(e in pairs) for e in edges)
            if len(p) not in first or key < first[len(p)][0]:
                first[len(p)] = key, p
        for j in range(1, 5):
            r = 3
            fam, _, _ = build(g, core, n, j, r, 2)
            d = 2
            while d**r <= len(fam):
                d += 1
            fam, hosts, bits = build(g, core, n, j, r, d)
            calls += 1
            for host in hosts:
                h = [(u, v) for u, v in edges if bits((u, v)) & host]
                assert all(sum(v in e for e in h) <= 2*d for v in range(n))
            for _, p in first.values():
                visits = [i for i, v in enumerate(p) if v in core]
                pieces = [bits(p[a:b+1]) for a, b in zip(visits, visits[1:]) if b-a == j]
                if pieces:
                    patterns += 1
                    for z in range(1, min(r, len(pieces))+1):
                        for sub in combinations(pieces, z):
                            assert sum(sub) in fam
                    assert any(h & sum(pieces) == sum(pieces) for h in hosts)
    print("length-layer constructions", calls, "nonempty canonical layer checks", patterns)


def test_more_detours():
    rng = Random(9912)
    stages = Counter()
    large = 0
    # Check the metric-ball lemma even when another branch could answer first.
    for i in range(900):
        n = rng.randrange(6, 12)
        edges = [e for e in combinations(range(n), 2) if rng.random() < 2.7/n]
        g = graph(n, edges)
        s, t = rng.sample(range(n), 2)
        ps = list(paths(g, s, t))
        ds, _ = distances(g, s)
        dt, _ = distances(g, t)
        for k in range(1, 6):
            p, stage = detour(g, s, t, k)
            eligible = [q for q in ps if len(q)-1 >= ds[t]+k]
            assert bool(p) == bool(eligible) and (not p or verify_witness(g, s, t, k, p))
            stages[stage] += 1
            if not eligible:
                continue
            d = ds[t]
            for q in eligible:
                if len(q) > min(map(len, eligible)) or len(q)-1-d <= 2*k:
                    continue
                if any(ds[a]-ds[b] >= 2*k for a, b in combinations(q, 2)):
                    continue
                z = next(j for j, v in enumerate(q) if j-ds[v] >= k)
                h = ds[q[z]]
                x, y = max(0, h-2*k), max(0, d-h-2*k)
                a = max(j for j, v in enumerate(q) if ds[v] == x)
                b = min(j for j, v in enumerate(q) if dt[v] == y)
                assert a < z < b and a == x and len(q)-1-b == y and 1 <= d-x-y <= 4*k
                large += 1
    assert large > 0
    # Widely separated unit detours, with no short interval collecting both.
    g = graph(32, [(i,i+1) for i in range(29)] + [(1,30),(30,2),(26,31),(31,27)])
    p, how = detour(g, 0, 29, 2)
    assert how == "layers" and verify_witness(g, 0, 29, 2, p)
    print("separated detours, distance 29, excess 2:", how)
    print("extra detour queries", sum(stages.values()), dict(sorted(stages.items())))
    print("large-excess metric-ball checks", large)


if __name__ == "__main__":
    test_ports()
    test_graphs()
    test_layers()
    test_more_detours()

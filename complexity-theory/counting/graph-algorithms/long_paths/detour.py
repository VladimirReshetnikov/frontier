"""Small-instance solver for the above-distance reduction in the paper.

Paths are tuples of zero-based vertices. The two oracle implementations here
use exhaustive search, so this module is only for validation.
"""
from collections import deque
import argparse
import json


def graph(n, edges):
    sets = [set() for _ in range(n)]
    for u, v in edges:
        if u == v or not 0 <= min(u, v) <= max(u, v) < n:
            raise ValueError("expected two distinct vertices in range")
        sets[u].add(v)
        sets[v].add(u)
    return tuple(tuple(sorted(a)) for a in sets)


def distances(g, a):
    d, p = {a: 0}, {a: (a,)}
    q = deque([a])
    while q:
        u = q.popleft()
        for v in g[u]:
            if v not in d:
                d[v] = d[u]+1
                p[v] = p[u]+(v,)
                q.append(v)
    return d, p


def paths(g, a, b, interior=None):
    """Depth-first enumeration of simple a-b paths on a permitted vertex set."""
    def visit(p):
        u = p[-1]
        if u == b:
            yield p
        else:
            for v in g[u]:
                if v not in p and (v == b or interior is None or v in interior):
                    yield from visit(p+(v,))
    yield from visit((a,))


def long_path(g, a, b, interior, threshold):
    return next((p for p in paths(g, a, b, interior) if len(p)-1 >= threshold), None)


def ordered_drop(g, s, t, ds, k):
    # Brute-force counterpart of the fixed three-linkage decision.
    for p in paths(g, s, t):
        high = 0
        for u in p:
            high = max(high, ds[u])
            if high-ds[u] >= 2*k:
                return p
    return None


def detour(g, s, t, k):
    if s == t or k < 1:
        raise ValueError("distinct terminals and a positive parameter required")
    ds, ps = distances(g, s)
    dt, pt = distances(g, t)
    if t not in ds or ds[t]+k >= len(g):
        return None, "bound"
    d = ds[t]
    p = ordered_drop(g, s, t, ds, k)
    if p:
        return p, "drop"
    # Search between disjoint metric balls. Their boundary vertices are fixed.
    for a in ds:
        for b in dt:
            x, y = ds[a], dt[b]
            if not 1 <= d-x-y <= 4*k:
                continue
            inside = {z for z in ds if ds[z] > x and dt[z] > y}
            seg = long_path(g, a, b, inside, d+k-x-y)
            if seg is not None:
                return ps[a][:-1]+seg+pt[b][-2::-1], "balls"
    # Store the largest certified lower bound on excess, capped at k.
    dp = {s: (0, (s,))}
    for u in sorted(ds, key=ds.get):
        if u not in dp or u == t or ds[u] >= d:
            continue
        e, pre = dp[u]
        for v in ds:
            gap = ds[v]-ds[u]
            if not 1 <= gap <= 2*k+1 or (v != t and ds[v] >= d):
                continue
            inside = {z for z in ds if ds[z] > ds[u] and (v == t or ds[z] < ds[v])}
            for h in range(k-e, -1, -1):
                if v in dp and dp[v][0] >= e+h:
                    break
                seg = long_path(g, u, v, inside, gap+h)
                if seg is not None:
                    dp[v] = (e+h, pre+seg[1:])
                    break
    if t in dp and dp[t][0] == k:
        return dp[t][1], "layers"
    return None, "no"


def verify_witness(g, s, t, k, p):
    ds, _ = distances(g, s)
    return (p[0] == s and p[-1] == t and len(p) == len(set(p))
            and all(v in g[u] for u, v in zip(p, p[1:])) and len(p)-1 >= ds[t]+k)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("instance", help="JSON with n, edges, s, t and k")
    args = parser.parse_args()
    with open(args.instance, encoding="utf8") as src:
        obj = json.load(src)
    G = graph(obj["n"], obj["edges"])
    P, stage = detour(G, obj["s"], obj["t"], obj["k"])
    if P:
        assert verify_witness(G, obj["s"], obj["t"], obj["k"], P)
    print(json.dumps({"path": P, "stage": stage, "length": None if not P else len(P)-1}))

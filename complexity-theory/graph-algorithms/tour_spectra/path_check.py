"""Exhaustive check of the optional-vertex reduction on four vertices.

Enumerate tours of the maximal transformed graph once. For each original
subgraph compare the projected edge sets with direct simple paths.
"""
from itertools import permutations
from collections import Counter


def transform(n, original):
    a,b = 3*n, 3*n+1
    g = {i:[] for i in range(b+1)}
    maps = {}
    for i in range(n):
        lo,mid,hi = 3*i,3*i+1,3*i+2
        g[lo].append(mid)
        g[hi].append(mid)
        g[mid].extend([lo,hi])
    for u,v in original:
        if u != n-1 and v != 0:
            g[3*u+2].append(3*v)
            maps[3*u+2,3*v] = (u,v)
    g[a].append(0)
    g[3*n-1].append(b)
    g[b].append(a)
    for v in range(1,n-1):
        g[b].append(3*v+2)
        g[3*v].append(a)
        for w in range(v+1,n-1):
            g[3*v].append(3*w+2)
    return g,maps,a


def enumerate_projected(g,maps,a):
    def walk(v,seen,edges):
        if len(seen) == len(g):
            if a in g[v]:
                yield frozenset(edges)
            return
        for w in g[v]:
            if w not in seen:
                e = maps.get((v,w))
                yield from walk(w,seen|{w},edges+([e] if e else []))
    return Counter(walk(a,{a},[]))


def direct(n,A):
    out = Counter()
    for k in range(n-1):
        for p in permutations(range(1,n-1),k):
            order = (0,)+p+(n-1,)
            path = frozenset(zip(order,order[1:]))
            if path <= A:
                out[path] += 1
    return out


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Assertions are required. Remove -O.")
    for n in (3,4,5,6,7):
        E = list(permutations(range(n),2))
        observed = enumerate_projected(*transform(n,E))
        assert observed == direct(n,set(E))
        print(f"Complete n={n}: {sum(observed.values())} tours, one per path.")
        if n == 4:
            for mask in range(1<<len(E)):
                A = {e for i,e in enumerate(E) if mask>>i & 1}
                assert Counter({k:c for k,c in observed.items() if k<=A}) == direct(n,A)
            print("All 4096 loopless four-vertex digraphs passed via edge restriction.")


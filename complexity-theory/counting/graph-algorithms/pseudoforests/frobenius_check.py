"""Appendix A: the supercommutative Frobenius algebra of superdimension 3 - 2 = 1.

Even part Q[b]/(b^3) with counit eps(1) = t, eps(b) = 0, eps(b^2) = 1; odd part spanned by a, c with
a*c = b^2.  Expanding its graph invariant gives: a sum over sets R of vertex-disjoint directed cycles
(the odd lines, sign -1 each) of the even-sector flow count in which the vertices on R are saturated.
The script checks, on all graphs with at most 5 vertices and 7 edges and several values of t, that
the result is t^(number of tree components) if the graph is a pseudoforest and 0 otherwise.
Run:  python3 -B frobenius_check.py
"""
import itertools, sys
from fractions import Fraction
T_VALUES=[1,2,3,-5]
t=None

def components(n, edges):
    parent = list(range(n))
    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]; x = parent[x]
        return x
    for u, v in edges:
        parent[find(u)] = find(v)
    comps = {}
    for v in range(n):
        comps.setdefault(find(v), [0, 0])[0] += 1
    for u, v in edges:
        comps[find(u)][1] += 1
    return list(comps.values())  # [vertices, edges]

def expected(n, edges):
    val = 1
    for nv, ne in components(n, edges):
        g = ne - nv + 1
        if g == 0: val *= t
        elif g == 1: val *= 1
        else: return 0
    return val

def directed_cycle_sets(n, edges):
    """all sets of vertex-disjoint directed cycles (length>=3 for simple graphs; also 2-cycles on parallel edges, loops excluded)"""
    # brute force: choose for each edge: unused, forward, backward; require each vertex in-degree==out-degree in {0,1}
    m = len(edges)
    for choice in itertools.product((0, 1, 2), repeat=m):
        outd = [0]*n; ind = [0]*n
        ok = True
        for (u, v), c in zip(edges, choice):
            if c == 1: outd[u] += 1; ind[v] += 1
            elif c == 2: outd[v] += 1; ind[u] += 1
        if any(o > 1 or i > 1 or o != i for o, i in zip(outd, ind)):
            continue
        # count cycles
        nxt = {}
        for (u, v), c in zip(edges, choice):
            if c == 1: nxt[u] = v
            elif c == 2: nxt[v] = u
        seen = set(); cyc = 0
        for s in nxt:
            if s in seen: continue
            cyc += 1; x = s
            while x not in seen:
                seen.add(x); x = nxt[x]
        yield choice, set(nxt.keys()), cyc

def even_sector(n, edges, used_edge, onR):
    """sum over half-edge exponents in {0,1,2} on edges not used by R.
       edge tensor: (0,2)=(2,0)=(1,1)=1, (2,2)=-t.  vertex: sum 0 -> t (or 1 if on R), sum 2 -> 1 (0 if on R), else 0."""
    free = [e for e, usd in zip(edges, used_edge) if not usd]
    total = 0
    opts = [((0, 2), 1), ((2, 0), 1), ((1, 1), 1), ((2, 2), -t)]
    for assign in itertools.product(opts, repeat=len(free)):
        s = [0]*n; w = 1
        for (u, v), ((i, j), c) in zip(free, assign):
            s[u] += i; s[v] += j; w *= c
        ok = True
        for v in range(n):
            if v in onR:
                if s[v] != 0: ok = False; break
            else:
                if s[v] == 0: w *= t
                elif s[v] == 2: pass
                else: ok = False; break
        if ok: total += w
    return total

def Z(n, edges):
    tot = 0
    for choice, onR, cyc in directed_cycle_sets(n, edges):
        used = [c != 0 for c in choice]
        tot += (-1)**cyc * even_sector(n, edges, used, onR)
    return tot

def all_graphs(n):
    pairs = list(itertools.combinations(range(n), 2))
    for k in range(len(pairs)+1):
        for es in itertools.combinations(pairs, k):
            yield list(es)

bad = 0; cnt = 0
for n in range(1, 6):
    for es in all_graphs(n):
        if len(es) > 7: continue
        cnt += 1
        for tv in T_VALUES:
            t = tv
            z = Z(n, es); ex = expected(n, es)
            if z != ex:
                bad += 1
                if bad < 10: print("MISMATCH", n, es, tv, z, ex)
print("graphs checked", cnt, "mismatches", bad)

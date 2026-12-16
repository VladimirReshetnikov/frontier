"""Lemma 6.1: a balanced grouping by the method of conditional expectations.

Phi(h) = sum over pairs g <= g' of (Y_{gg'} - mu_{gg'})^2, where Y_{gg'} counts the edges with one
end in group g and the other in g'.  For independent uniform h, E Phi <= (2*Delta - 1)|E|.
The greedy rule below never increases the conditional expectation, computed exactly with Fractions.
"""
from fractions import Fraction as Fr
from itertools import product


def expected_phi(n, edges, K, partial):
    """Exact E[Phi | h(v) = partial[v] for assigned v], other vertices independent and uniform."""
    m = len(edges)
    dist = []
    for v in range(n):
        if v in partial:
            dist.append([Fr(int(g == partial[v])) for g in range(K)])
        else:
            dist.append([Fr(1, K)] * K)
    inc = [[] for _ in range(n)]
    for i, (u, w) in enumerate(edges):
        inc[u].append(i)
        inc[w].append(i)

    def ind(e, g, g2, assign):
        u, w = edges[e]
        a, b = assign[u], assign[w]
        return (a == g and b == g2) or (a == g2 and b == g)

    total = Fr(0)
    for g in range(K):
        for g2 in range(g, K):
            mu = Fr(m if g == g2 else 2 * m, K * K)
            pe = []
            for (u, w) in edges:
                p = dist[u][g] * dist[w][g2]
                if g != g2:
                    p += dist[u][g2] * dist[w][g]
                pe.append(p)
            s1 = sum(pe)
            val = (s1 - mu) ** 2                         # (E Y - mu)^2 ...
            for e in range(m):                           # ... plus the variance of Y
                near = set(inc[edges[e][0]]) | set(inc[edges[e][1]])
                for e2 in near:
                    verts = sorted(set(edges[e]) | set(edges[e2]))
                    joint = Fr(0)
                    for choice in product((g, g2) if g != g2 else (g,), repeat=len(verts)):
                        assign = dict(zip(verts, choice))
                        if ind(e, g, g2, assign) and ind(e2, g, g2, assign):
                            pr = Fr(1)
                            for v in verts:
                                pr *= dist[v][assign[v]]
                            joint += pr
                    val += joint - pe[e] * pe[e2]
            total += val
    return total


def balanced_grouping(n, edges, K):
    partial = {}
    for v in range(n):
        best = None
        for g in range(K):
            partial[v] = g
            val = expected_phi(n, edges, K, partial)
            if best is None or val < best[0]:
                best = (val, g)
        partial[v] = best[1]
    return [partial[v] for v in range(n)]


def pair_counts(n, edges, K, h):
    Y = {}
    for u, w in edges:
        key = tuple(sorted((h[u], h[w])))
        Y[key] = Y.get(key, 0) + 1
    return Y


def phi_value(n, edges, K, h):
    m = len(edges)
    Y = pair_counts(n, edges, K, h)
    return sum((Fr(Y.get((g, g2), 0)) - Fr(m if g == g2 else 2 * m, K * K)) ** 2
               for g in range(K) for g2 in range(g, K))

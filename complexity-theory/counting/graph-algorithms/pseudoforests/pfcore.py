"""Direct (definition-level) computations for pseudoforests and bicircular matroids.

A multigraph is (n, edges) with vertices 0..n-1 and edges a list of pairs (u, w), u != w
(parallel edges allowed, loops not).  Everything here is brute force from the definitions;
nothing in this file uses the identities of the paper.
"""
from itertools import combinations, product
from math import comb


def components(n, edges, verts=None):
    """List of (vertex_count, edge_count) for the components of the graph (verts, edges)."""
    verts = list(range(n)) if verts is None else list(verts)
    parent = {v: v for v in verts}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for u, w in edges:
        parent[find(u)] = find(w)
    out = {}
    for v in verts:
        out.setdefault(find(v), [0, 0])[0] += 1
    for u, w in edges:
        out[find(u)][1] += 1
    return [tuple(c) for c in out.values()]


def is_pseudoforest(n, edges, verts=None):
    return all(e <= v for v, e in components(n, edges, verts))


def tree_components(n, edges, verts=None):
    return sum(1 for v, e in components(n, edges, verts) if e == v - 1)


def induced_edges(edges, S):
    S = set(S)
    return [(u, w) for (u, w) in edges if u in S and w in S]


def phi_direct(n, edges):
    """Coefficients c[(j, k)] of  Phi(v, x) = sum_A v^|A| x^t(A)  written as
    sum c[(j,k)] v^j (x-1)^k,  i.e. x^t expanded in powers of (x-1)."""
    out = {}
    m = len(edges)
    for mask in range(1 << m):
        A = [edges[i] for i in range(m) if mask >> i & 1]
        t = tree_components(n, A)
        for k in range(t + 1):
            key = (len(A), k)
            out[key] = out.get(key, 0) + comb(t, k)
    return {k: c for k, c in out.items() if c}


def psi_direct(n, edges):
    """Coefficients c[(s, tau)] of Psi(z, t) = sum over S with G[S] a pseudoforest of z^|S| t^tau(G[S])."""
    out = {}
    for mask in range(1 << n):
        S = [v for v in range(n) if mask >> v & 1]
        E = induced_edges(edges, S)
        if is_pseudoforest(n, E, S):
            key = (len(S), tree_components(n, E, S))
            out[key] = out.get(key, 0) + 1
    return out


def bicircular_rank_bruteforce(n, edges, mask):
    """Rank of the edge set `mask` in the bicircular matroid: the largest pseudoforest inside it."""
    idx = [i for i in range(len(edges)) if mask >> i & 1]
    for r in range(len(idx), -1, -1):
        for sub in combinations(idx, r):
            if is_pseudoforest(n, [edges[i] for i in sub]):
                return r
    return 0


def tutte_bicircular_bruteforce(n, edges):
    """Tutte polynomial of B(G) from the matroid definition, as {(i, j): coeff} in (x-1)^i (y-1)^j."""
    m = len(edges)
    rE = bicircular_rank_bruteforce(n, edges, (1 << m) - 1)
    out = {}
    for mask in range(1 << m):
        r = bicircular_rank_bruteforce(n, edges, mask)
        key = (rE - r, bin(mask).count("1") - r)
        out[key] = out.get(key, 0) + 1
    return out


def tutte_bicircular_from_phi(n, edges, phi_xpow):
    """Same polynomial obtained from N(j, tau) = #{A : |A| = j, t(A) = tau} via r(A) = n - t(A).
    `phi_xpow` maps (j, tau) -> N(j, tau)."""
    tE = tree_components(n, edges)
    out = {}
    for (j, tau), c in phi_xpow.items():
        key = (tau - tE, j - n + tau)
        out[key] = out.get(key, 0) + c
    return out


def xminus1_to_xpow(coeffs):
    """Convert {(j,k): c} in v^j (x-1)^k to {(j,tau): N} in v^j x^tau."""
    out = {}
    for (j, k), c in coeffs.items():
        for tau in range(k + 1):
            key = (j, tau)
            out[key] = out.get(key, 0) + c * comb(k, tau) * (-1) ** (k - tau)
    return {k: c for k, c in out.items() if c}


def all_multigraphs(n, max_edges, max_mult=1):
    pairs = list(combinations(range(n), 2))
    for mults in product(range(max_mult + 1), repeat=len(pairs)):
        if sum(mults) <= max_edges:
            edges = []
            for p, k in zip(pairs, mults):
                edges += [p] * k
            yield edges

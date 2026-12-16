#!/usr/bin/env python3
"""Exact checks for the theta mask with internally disjoint paths of lengths 2, 3, 3."""
from collections import Counter
from fractions import Fraction
from itertools import product

PATHS = ((0, 2, 1), (0, 3, 4, 1), (0, 5, 6, 1))
EDGES = tuple(edge for path in PATHS for edge in zip(path, path[1:]))
V = 7
M = len(EDGES)


def rank_mod_p(matrix, p):
    a = [row[:] for row in matrix]
    r = 0
    for col in range(len(a)):
        pivot = next((i for i in range(r, len(a)) if a[i][col] % p), None)
        if pivot is None:
            continue
        a[pivot], a[r] = a[r], a[pivot]
        inverse = pow(a[r][col] % p, -1, p)
        for i in range(r + 1, len(a)):
            coeff = a[i][col] * inverse % p
            if coeff:
                for j in range(col, len(a)):
                    a[i][j] = (a[i][j] - coeff * a[r][j]) % p
        r += 1
    return r


def alternating_matrix(weights):
    a = [[0] * V for _ in range(V)]
    for (u, v), t in zip(EDGES, weights):
        a[u][v], a[v][u] = t, -t
    return a


def has_cycle(weights):
    parent = list(range(V))

    def root(u):
        while u != parent[u]:
            u = parent[u]
        return u

    for (u, v), t in zip(EDGES, weights):
        if t == 0:
            continue
        u, v = root(u), root(v)
        if u == v:
            return True
        parent[u] = v
    return False


def rank_four_counts(p):
    found = Counter()
    cyclic_ranks = set()
    for weights in product(range(p), repeat=M):
        if has_cycle(weights):
            rank = rank_mod_p(alternating_matrix(weights), p)
            cyclic_ranks.add(rank)
            if rank == 4:
                found[sum(t != 0 for t in weights)] += 1
    assert min(cyclic_ranks) == 4
    assert found == {5: 2 * (p - 1) ** 5, 6: (p - 1) ** 5}
    return dict(sorted(found.items()))


def deletion_polynomials():
    # For frequency t, store the coefficients of the unnormalized Fourier
    # transform as a polynomial in N. The normalizing denominator is (N-1)^V.
    polynomials = []
    subsets = [tuple(i for i in range(V) if mask >> i & 1) for mask in range(1 << V)]
    for mask in range(1 << M):
        weights = [(mask >> j) & 1 for j in range(M)]
        a = alternating_matrix(weights)
        coeffs = [0] * (V + 1)
        for s in subsets:
            sub = [[a[i][j] for j in s] for i in s]
            rank = rank_mod_p(sub, 2)
            assert rank % 2 == 0
            coeffs[len(s) - rank // 2] += (-1) ** (V - len(s))
        polynomials.append(coeffs)
    return polynomials


def inverse_walsh_counts(polynomials, N):
    # After inversion each atom count is in units of 1/(N-1)^V.
    a = [sum(c * N**j for j, c in enumerate(cs)) for cs in polynomials]
    half = 1
    while half < len(a):
        for start in range(0, len(a), 2 * half):
            for j in range(start, start + half):
                x, y = a[j], a[j + half]
                a[j], a[j + half] = x + y, x - y
        half *= 2
    assert all(x >= 0 and x % (1 << M) == 0 for x in a)
    counts = [x >> M for x in a]
    assert sum(counts) == (N - 1) ** V
    return counts


def direct_counts_F2_dimension_two():
    counts = [0] * (1 << M)
    for labels in product((1, 2, 3), repeat=V):
        # In the binary symplectic plane, distinct nonzero vectors pair to 1.
        mask = sum((labels[u] != labels[v]) << j for j, (u, v) in enumerate(EDGES))
        counts[mask] += 1
    return counts


def chi_square(counts, N):
    marginal_one = Fraction(N, 2 * (N - 1))
    marginal_zero = 1 - marginal_one
    total = (N - 1) ** V
    terms = []
    for y, count in enumerate(counts):
        k = y.bit_count()
        q = marginal_one**k * marginal_zero**(M - k)
        p = Fraction(count, total)
        terms.append((p - q) ** 2 / q)
    return sum(terms)


def prism_short_cycles(m):
    """Count unoriented simple cycles through length 6 after subdividing each rung."""
    graph = {i: set() for i in range(3 * m)}

    def edge(u, v):
        graph[u].add(v)
        graph[v].add(u)

    for i in range(m):
        j = (i + 1) % m
        edge(i, j)
        edge(m + i, m + j)
        edge(i, 2 * m + i)
        edge(2 * m + i, m + i)

    counts = Counter()
    for start in graph:
        # Root a cycle at its smallest vertex, and count one orientation.
        def visit(path):
            for w in graph[path[-1]]:
                if w == start:
                    if len(path) >= 3 and path[1] < path[-1]:
                        counts[len(path)] += 1
                elif w > start and w not in path and len(path) < 6:
                    visit(path + [w])
        visit([start])
    return dict(counts)


def main():
    print("Theta mask with path lengths 2,3,3: 7 vertices; 8 edges.")
    for p in (2, 3):
        counts = rank_four_counts(p)
        print(f"F_{p} exhaustive cyclic rank-four frequencies by support size: {counts}")
    for m in (7, 9):
        counts = prism_short_cycles(m)
        assert counts == {6: m}
        print(f"Subdivided-rung {m}-prism: cycles through length 6: {counts}")
    polynomials = deletion_polynomials()
    assert inverse_walsh_counts(polynomials, 4) == direct_counts_F2_dimension_two()
    print("N=4: all 256 atom counts match enumeration of 2187 nonzero labelings.")
    print("Binary chi-square computed exactly; displayed decimals rounded.")
    print("      N            chi-square      N^4 chi-square")
    for n in range(1, 7):
        N = 4**n
        chi = chi_square(inverse_walsh_counts(polynomials, N), N)
        print(f"{N:7d}    {float(chi):18.11g}    {float(chi * N**4):15.10f}")


if __name__ == "__main__":
    main()

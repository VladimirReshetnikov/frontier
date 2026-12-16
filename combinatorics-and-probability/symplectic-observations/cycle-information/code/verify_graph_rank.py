#!/usr/bin/env python3
"""Exact, independent checks for the symplectic graph likelihood theorem.

Python standard library only. Uses direct vector enumeration separately from
the principal-rank Fourier formula, then checks the first-order scores.
"""
from fractions import Fraction
from itertools import combinations, product
from collections import Counter
import json
from pathlib import Path


def binary_rank(rows, columns):
    rows = list(rows)
    r = 0
    for col in range(columns):
        pivot = next((j for j in range(r, len(rows)) if (rows[j] >> col) & 1), None)
        if pivot is None:
            continue
        rows[r], rows[pivot] = rows[pivot], rows[r]
        for j in range(len(rows)):
            if j != r and (rows[j] >> col) & 1:
                rows[j] ^= rows[r]
        r += 1
    return r


def rows_from_edges(vertices, edges, frequency):
    index = {v: j for j, v in enumerate(vertices)}
    rows = [0] * len(vertices)
    for j, (a, b) in enumerate(edges):
        if (frequency >> j) & 1 and a in index and b in index:
            rows[index[a]] |= 1 << index[b]
            rows[index[b]] |= 1 << index[a]
    return rows


def fourier_coefficient(v, edges, frequency, N):
    numerator = 0
    for mask in range(1 << v):
        vertices = [j for j in range(v) if (mask >> j) & 1]
        r = binary_rank(rows_from_edges(vertices, edges, frequency), len(vertices))
        numerator += (-1) ** (v - len(vertices)) * N ** (len(vertices) - r // 2)
    return Fraction(numerator, (N - 1) ** v)


def fourier_law(v, edges, N):
    m = 1 << len(edges)
    coefficients = [fourier_coefficient(v, edges, t, N) for t in range(m)]
    law = [sum(((-1) ** ((t & y).bit_count() & 1)) * coefficients[t]
               for t in range(m)) / m for y in range(m)]
    assert sum(law) == 1 and min(law) >= 0
    return law


def direct_law(v, edges, n):
    N = 1 << (2 * n)
    mask = (1 << n) - 1
    def pairing(x, y):
        return (((x & mask) & (y >> n)).bit_count()
                + ((x >> n) & (y & mask)).bit_count()) & 1
    counts = Counter()
    for xs in product(range(1, N), repeat=v):
        y = sum(pairing(xs[a], xs[b]) << j for j, (a, b) in enumerate(edges))
        counts[y] += 1
    return [Fraction(counts[y], (N - 1) ** v) for y in range(1 << len(edges))]


def reference_law(edges, N):
    return [Fraction(N ** y.bit_count() * (N - 2) ** (len(edges) - y.bit_count()),
                     (2 * (N - 1)) ** len(edges))
            for y in range(1 << len(edges))]


def rank_two_nonstars(v, edges):
    answer = []
    for t in range(1, 1 << len(edges)):
        if binary_rank(rows_from_edges(list(range(v)), edges, t), v) != 2:
            continue
        support = [e for j, e in enumerate(edges) if (t >> j) & 1]
        if any(all(vertex in e for e in support) for vertex in range(v)):
            continue
        answer.append(t)
    return answer


def summary(y):
    # Edge order is 01,02,03,12,13,23. Triangle basis rooted at vertex 3.
    return (((y >> 0) ^ (y >> 2) ^ (y >> 4)) & 1) | \
           ((((y >> 1) ^ (y >> 2) ^ (y >> 5)) & 1) << 1) | \
           ((((y >> 3) ^ (y >> 4) ^ (y >> 5)) & 1) << 2)


def aggregate(law):
    answer = [Fraction(0) for _ in range(8)]
    for y, p in enumerate(law):
        answer[summary(y)] += p
    return answer


def tv(P, Q):
    return sum(abs(p - q) for p, q in zip(P, Q)) / 2


def chi2(P, Q):
    return sum((p - q) ** 2 / q for p, q in zip(P, Q))


def main():
    results = {"direct_checks": [], "K4": [], "clique_counts": []}
    k4edges = list(combinations(range(4), 2))
    examples = [("K3", 3, list(combinations(range(3), 2)), 1),
                ("K4", 4, k4edges, 1), ("K4", 4, k4edges, 2),
                ("C5", 5, [(0, 1), (1, 2), (2, 3), (3, 4), (0, 4)], 1)]
    for name, v, edges, n in examples:
        N = 1 << (2 * n)
        P = fourier_law(v, edges, N)
        assert P == direct_law(v, edges, n)
        results["direct_checks"].append({"graph": name, "n": n,
                                         "assignments": (N-1)**v, "passed": True})
    for v in [3, 4, 5]:
        edges = list(combinations(range(v), 2))
        terms = rank_two_nonstars(v, edges)
        expected = ((2**v - 1) * (2**v - 2) // 6
                    - v * (2**(v-1) - 1) + v * (v-1) // 2)
        assert len(terms) == expected
        cycle_terms = [t for t in terms
                       if all(row.bit_count() % 2 == 0
                              for row in rows_from_edges(list(range(v)), edges, t))]
        cycle_expected = (2**(v-1) - 1) * (2**(v-1) - 2) // 6
        assert len(cycle_terms) == cycle_expected
        score = [sum((-1)**((t & y).bit_count() & 1) for t in terms)
                 for y in range(1 << len(edges))]
        for y, f in enumerate(score):
            rows = rows_from_edges(list(range(v)), edges, y)
            nullity = v - binary_rank(rows, v)
            zero_rows = rows.count(0)
            closed = ((2**(v+nullity) - 3*2**v + 2) // 6
                      - 2**(v-1)*zero_rows + v + len(edges) - 2*y.bit_count())
            assert closed == f
            zrows = [0] * (v-1)
            for i in range(v-1):
                for j in range(i+1, v-1):
                    bit = ((rows[i] >> j) ^ (rows[i] >> (v-1))
                           ^ (rows[v-1] >> j)) & 1
                    zrows[i] |= bit << j
                    zrows[j] |= bit << i
            znullity = v-1-binary_rank(zrows, v-1)
            gclosed = (2**(v-1+znullity)-3*2**(v-1)+2)//6
            gsum = sum((-1)**((t & y).bit_count() & 1) for t in cycle_terms)
            assert gclosed == gsum
        assert sum(score) == 0
        assert Fraction(sum(f*f for f in score), len(score)) == expected
        results["clique_counts"].append({"vertices": v, "full_information": expected,
                                         "cycle_information": cycle_expected})
    for n in [1, 2, 3, 4, 5, 6, 8]:
        N = 1 << (2*n)
        P, Q = fourier_law(4, k4edges, N), reference_law(k4edges, N)
        PC, QC = aggregate(P), aggregate(Q)
        cycle_tv_formula = Fraction(N*N*(7*N-10), 8*(N-1)**4)
        assert tv(PC, QC) == cycle_tv_formula
        if n >= 2:
            full_tv_formula = Fraction(N*N*(89*N**3-381*N*N+567*N-284), 64*(N-1)**6)
            assert tv(P,Q) == full_tv_formula
        results["K4"].append({"n": n, "N": N,
                              "full_tv": str(tv(P,Q)), "cycle_tv": str(tv(PC,QC)),
                              "N_full_tv": float(N*tv(P,Q)),
                              "N_cycle_tv": float(N*tv(PC,QC)),
                              "N2_full_chi2": float(N*N*chi2(P,Q)),
                              "N2_cycle_chi2": float(N*N*chi2(PC,QC))})
    out = Path(__file__).resolve().parent.parent / "data" / "graph_rank_checks.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(results, indent=2) + "\n")
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()

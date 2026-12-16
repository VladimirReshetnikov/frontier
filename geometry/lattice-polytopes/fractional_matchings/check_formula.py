#!/usr/bin/env python3
"""Independent finite checks of the h-star formula for Delta <= P <= 2 Delta.

Python 3, standard library. Run "python3 check_formula.py" to regenerate the
counts. The point oracle works with exact integers. Timings depend on the host.
"""
from collections import Counter
from itertools import combinations, product
from math import comb
from time import perf_counter


def points(n, budget):
    """Nonnegative integral vectors of coordinate sum at most budget."""
    if n == 0:
        yield ()
    else:
        for first in range(budget + 1):
            for tail in points(n - 1, budget - first):
                yield (first,) + tail


def neighbors(n, edges):
    adjacent = [set() for _ in range(n)]
    for i, j in edges:
        adjacent[i].add(j)
        adjacent[j].add(i)
    return adjacent


def covered_sizes(n, edges):
    """A bipartite perfect matching is a permutation using allowed arrows."""
    adjacent = neighbors(n, edges)
    answer = [0] * (n + 1)
    for mask in range(1 << n):
        allowed = {i for i in range(n) if mask >> i & 1}
        owner = {}

        def augment(i, seen):
            for j in adjacent[i] & allowed:
                if j in seen:
                    continue
                seen.add(j)
                if j not in owner or augment(owner[j], seen):
                    owner[j] = i
                    return True
            return False

        if all(augment(i, set()) for i in allowed):
            answer[len(allowed)] += 1
    return answer


def predicted(n, edges, signed=False):
    counts = covered_sizes(n, edges)
    answer = [0] * (n + 1)
    for j, ways in enumerate(counts):
        degree = (j + 1) // 2
        if signed:
            for h in range(n - j + 1):
                answer[degree + h] += ways * 2**j * comb(n - j, h)
        else:
            answer[degree] += ways
    return answer


def dual_normals(n, edges):
    # Twice the nonnegative polar has y_i <= 2, y_i+y_j <= 2 on
    # ordinary edges, and y_i <= 1 at a loop. The fractional stable-set
    # polytope is half integral in its usual normalization.
    feasible = [y for y in product(range(3), repeat=n)
                if all(y[i] + y[j] <= 2 for i, j in edges)]
    return [y for y in feasible
            if not any(y != z and all(a <= b for a, b in zip(y, z))
                       for z in feasible)]


def doubled_heights(n, edges, limit, signed=False):
    normals = dual_normals(n, edges)
    hist = Counter()
    for x in points(n, 2 * limit):
        height = max(sum(a * b for a, b in zip(x, y)) for y in normals)
        if height <= 2 * limit:
            hist[height] += 2**sum(a != 0 for a in x) if signed else 1
    return hist


def lattice_counts(hist, n):
    return [sum(v for j, v in hist.items() if j <= 2 * k)
            for k in range(n + 1)]


def check_half_dilations(n, edges, hist):
    """Compare every doubled lattice height through 2n, before rounding."""
    sizes = covered_sizes(n, edges)
    for height in range(2*n + 1):
        expected = 0
        for j, ways in enumerate(sizes):
            gap = height - j
            if gap >= 0 and gap % 2 == 0:
                expected += ways * comb(n - 1 + gap//2, n - 1)
        if expected != hist[height]:
            raise AssertionError(("half-height", edges, height, expected, hist[height]))


def actual_hstar(counts):
    n = len(counts) - 1
    return [sum((-1)**j * comb(n + 1, j) * counts[i - j]
                for j in range(i + 1)) for i in range(n + 1)]


def determinant(rows):
    if len(rows) == 1:
        return rows[0][0]
    return sum((-1)**j * a * determinant([r[:j] + r[j + 1:] for r in rows[1:]])
               for j, a in enumerate(rows[0]) if a)


def hull_counts(n, edges):
    # Exact independent hull oracle: every facet away from the origin
    # lies on n linearly independent input vertices. Facets through 0
    # impose only x_i >= 0 because Delta is contained in P.
    vertices = [tuple(int(k == i) for k in range(n)) for i in range(n)]
    vertices += [tuple(int(k == i) + int(k == j) for k in range(n))
                 for i, j in edges]
    facets = set()
    for rows in combinations(vertices, n):
        bound = determinant(rows)
        if not bound:
            continue
        normal = tuple(determinant([r[:j] + (1,) + r[j + 1:] for r in rows])
                       for j in range(n))
        if bound < 0:
            normal, bound = tuple(-a for a in normal), -bound
        if all(sum(a * b for a, b in zip(v, normal)) <= bound for v in vertices):
            facets.add((normal, bound))
    counts = [0] * (n + 1)
    for x in points(n, 2 * n):
        k = max(-(-sum(a * b for a, b in zip(x, y)) // d) for y, d in facets)
        for j in range(max(k, 0), n + 1):
            counts[j] += 1
    return counts


def cycle(n, start=0):
    return [(start + i, start + (i + 1) % n) for i in range(n)]


def check(label, n, edges, counts, check_hull=False):
    model = predicted(n, edges)
    actual = actual_hstar(counts)
    if actual != model:
        raise AssertionError((label, model, actual, counts))
    if check_hull and hull_counts(n, edges) != counts:
        raise AssertionError(("supporting facets", label, counts))
    return actual


def main():
    started = perf_counter()
    for n in range(1, 5):
        possible = [(i, j) for i in range(n) for j in range(i, n)]
        for mask in range(1 << len(possible)):
            edges = [e for j, e in enumerate(possible) if mask >> j & 1]
            hist = doubled_heights(n, edges, n)
            check_half_dilations(n, edges, hist)
            counts = lattice_counts(hist, n)
            check(mask, n, edges, counts, check_hull=n <= 3)
        print(f"n={n}: all {1 << len(possible)} labeled graphs with optional loops passed at integer and half-integer dilations."
              + (" Supporting-facet count also passed for each graph." if n <= 3 else ""))

    for n in range(1, 5):
        possible = list(combinations(range(n), 2))
        for mask in range(1 << len(possible)):
            edges = [edge for j, edge in enumerate(possible) if mask >> j & 1]
            counts = lattice_counts(doubled_heights(n, edges, n, signed=True), n)
            hstar = actual_hstar(counts)
            if hstar != predicted(n, edges, signed=True):
                raise AssertionError(("signed", n, edges, counts, hstar))
        print(f"Signed type B, n={n}: all {1 << len(possible)} labeled simple graphs passed.")

    n = 5
    edges = cycle(5)
    counts = lattice_counts(doubled_heights(n, edges, n, signed=True), n)
    hstar = actual_hstar(counts)
    if hstar != predicted(n, edges, signed=True):
        raise AssertionError(("signed C5", counts, hstar))
    print(f"Signed type B, C5: lattice counts {counts}; h* {hstar}.")

    for label, n, edges in [
            ("C5", 5, cycle(5)),
            ("C5 plus one chord", 5, cycle(5) + [(0, 2)]),
            ("C5 plus one loop", 5, cycle(5) + [(0, 0)]),
            ("C6", 6, cycle(6)),
            ("C5 plus an isolated vertex", 6, cycle(5)),
            ("tree with arms 1,2,2", 6, [(0, 1), (0, 2), (2, 3), (0, 4), (4, 5)])]:
        counts = lattice_counts(doubled_heights(n, edges, n), n)
        answer = check(label, n, edges, counts)
        if label in ("C5 plus an isolated vertex", "tree with arms 1,2,2"):
            if answer != [1, 5, 5, 1, 0, 0, 0]:
                raise AssertionError(("six-vertex pair", label, answer))
        print(f"{label}: lattice counts {counts}; h* {answer}.")

    # The polar constraints factor by component, so support functions
    # add. Convolve actual half-unit height counts before rounding them.
    # Rounding each component separately would give a different answer.
    n = 10
    one = doubled_heights(5, cycle(5), n)
    both = Counter()
    for a, ca in one.items():
        for b, cb in one.items():
            if a + b <= 2 * n:
                both[a + b] += ca * cb
    counts = lattice_counts(both, n)
    answer = check("two disjoint C5", n, cycle(5) + cycle(5, start=5), counts)
    print(f"Two disjoint C5: lattice counts {counts}; h* {answer}.")
    print(f"All checks passed in {perf_counter() - started:.2f} seconds.")


if __name__ == "__main__":
    main()

"""Small exact reference oracles for the structured-matrix corollaries.

These routines enumerate subsets, permutations, or edge sets.  They validate
the completion-count semantics and sparse-moment reconstruction in the paper;
they do NOT implement its fast transfer factorization or tensor contraction.
Only the Python standard library is used, and all arithmetic is exact.
"""

from collections import Counter
from itertools import combinations, permutations
from math import factorial
from typing import NamedTuple

from moments import IndicatorResult, histogram_moment, positive_indicator
from spectrum import SpectrumResult, recover_spectrum


def binary_square(matrix):
    """Return a validated square 0--1 matrix as tuples."""
    matrix = tuple(tuple(row) for row in matrix)
    n = len(matrix)
    if any(len(row) != n for row in matrix):
        raise ValueError("expected a square matrix")
    if any(type(x) is not int or x not in (0, 1)
           for row in matrix for x in row):
        raise ValueError("entries must be integer zero or one")
    return matrix


def toeplitz_matrix(n, diagonals):
    """Build A[i,j] = diagonals[n-1+j-i], with 2n-1 supplied entries."""
    diagonals = tuple(diagonals)
    if type(n) is not int or n < 1 or len(diagonals) != 2 * n - 1:
        raise ValueError("a positive order and 2n-1 diagonals are required")
    return binary_square(tuple(tuple(diagonals[n - 1 + j - i]
                                     for j in range(n)) for i in range(n)))


def symmetric_toeplitz_graph(n, distances):
    """Simple graph whose edges join pairs at one of the given distances."""
    if type(n) is not int or n < 1:
        raise ValueError("a positive order is required")
    distances = frozenset(distances)
    if any(type(d) is not int or not 1 <= d < n for d in distances):
        raise ValueError("edge distances must lie between 1 and n-1")
    return tuple(tuple(int(abs(i - j) in distances) for j in range(n))
                 for i in range(n))


def _indices(n, indices):
    indices = tuple(indices)
    if (any(type(i) is not int or not 0 <= i < n for i in indices)
            or len(set(indices)) != len(indices)):
        raise ValueError("indices must be distinct and in range")
    return indices


def subsets_with_prefix(n, k, prefix=()):
    """Yield k-subsets whose first membership bits equal prefix."""
    prefix = tuple(prefix)
    if (type(n) is not int or n < 0 or type(k) is not int or not 0 <= k <= n
            or len(prefix) > n
            or any(type(bit) is not int or bit not in (0, 1) for bit in prefix)):
        raise ValueError("invalid subset size or membership prefix")
    for subset in combinations(range(n), k):
        present = set(subset)
        if all((i in present) == bool(bit) for i, bit in enumerate(prefix)):
            yield subset


def permanent_minor(matrix, rows, columns):
    """Permanent by permutation enumeration, including the empty value 1."""
    matrix = binary_square(matrix)
    rows = _indices(len(matrix), rows)
    columns = _indices(len(matrix), columns)
    if len(rows) != len(columns):
        raise ValueError("a square minor is required")
    return sum(all(matrix[i][j] for i, j in zip(rows, perm))
               for perm in permutations(columns))


def matching_fibers(matrix, rows, prefix=()):
    """Map each admissible column set C to per A[R,C], retaining zero fibers."""
    matrix = binary_square(matrix)
    rows = _indices(len(matrix), rows)
    return {columns: permanent_minor(matrix, rows, columns)
            for columns in subsets_with_prefix(len(matrix), len(rows), prefix)}


def _graph(matrix):
    matrix = binary_square(matrix)
    n = len(matrix)
    if any(matrix[i][i] for i in range(n)) or any(
            matrix[i][j] != matrix[j][i] for i in range(n) for j in range(i)):
        raise ValueError("expected a simple undirected adjacency matrix")
    return matrix


def determinant_bareiss(rows):
    """Exact integer determinant by fraction-free elimination and pivoting."""
    a = [list(row) for row in rows]
    n = len(a)
    if any(len(row) != n or any(type(x) is not int for x in row) for row in a):
        raise ValueError("expected a square integer matrix")
    if n == 0:
        return 1
    sign, previous = 1, 1
    for k in range(n - 1):
        pivot_row = next((i for i in range(k, n) if a[i][k]), None)
        if pivot_row is None:
            return 0
        if pivot_row != k:
            a[k], a[pivot_row] = a[pivot_row], a[k]
            sign = -sign
        pivot = a[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                numerator = a[i][j] * pivot - a[i][k] * a[k][j]
                if numerator % previous:
                    raise ArithmeticError("Bareiss division was not exact")
                a[i][j] = numerator // previous
            a[i][k] = 0
        previous = pivot
    return sign * a[-1][-1]


def tree_count_matrix_tree(matrix, vertices):
    """Spanning trees of the induced graph by a Laplacian cofactor.

    A singleton has one tree.  The empty set is assigned zero here, so the
    positive support is precisely the nonempty connected induced sets.
    """
    matrix = _graph(matrix)
    vertices = _indices(len(matrix), vertices)
    if not vertices:
        return 0
    laplacian = [[sum(matrix[i][h] for h in vertices) if i == j
                  else -matrix[i][j] for j in vertices] for i in vertices]
    return determinant_bareiss([row[:-1] for row in laplacian[:-1]])


def tree_count_enumerate(matrix, vertices):
    """Independent spanning-tree oracle: enumerate k-1 edges and test cycles."""
    matrix = _graph(matrix)
    vertices = _indices(len(matrix), vertices)
    if not vertices:
        return 0
    edges = [(i, j) for i, j in combinations(vertices, 2) if matrix[i][j]]
    answer = 0
    for chosen in combinations(edges, len(vertices) - 1):
        parent = {v: v for v in vertices}

        def root(v):
            while parent[v] != v:
                v = parent[v]
            return v

        for i, j in chosen:
            ri, rj = root(i), root(j)
            if ri == rj:
                break
            parent[ri] = rj
        else:
            # An acyclic graph on k vertices with k-1 edges is a tree.
            answer += 1
    return answer


def induced_connected(matrix, vertices):
    """Direct breadth-first connectivity check, independent of tree counts."""
    matrix = _graph(matrix)
    vertices = _indices(len(matrix), vertices)
    if not vertices:
        return False
    reached = {vertices[0]}
    frontier = [vertices[0]]
    for v in frontier:
        for w in vertices:
            if matrix[v][w] and w not in reached:
                reached.add(w)
                frontier.append(w)
    return len(reached) == len(vertices)


def connected_fibers(matrix, k, prefix=()):
    """Map admissible k-sets S to their number of induced spanning trees."""
    matrix = _graph(matrix)
    return {vertices: tree_count_matrix_tree(matrix, vertices)
            for vertices in subsets_with_prefix(len(matrix), k, prefix)}


class FiniteProfile(NamedTuple):
    fibers: dict
    indicator: IndicatorResult
    spectrum: SpectrumResult

    @property
    def count(self):
        return self.indicator.count

    def moment(self, t):
        if type(t) is not int or t < 1:
            raise ValueError("positive integral moments are required")
        return sum(value ** t for value in self.fibers.values())

    def histogram(self):
        """Histogram of positive completion levels, recovered from moments."""
        return self.spectrum.histogram()


def completion_profile(fibers, maximum):
    """Recover support and all positive levels from an explicit finite oracle."""
    if type(maximum) is not int or maximum < 1:
        raise ValueError("a positive integer upper bound is required")
    fibers = dict(fibers)
    if any(type(value) is not int or not 0 <= value <= maximum
           for value in fibers.values()):
        raise ValueError("completion counts must be nonnegative bounded integers")
    oracle = histogram_moment(Counter(fibers.values()))
    indicator = positive_indicator(oracle)
    spectrum = recover_spectrum(indicator, (maximum - 1).bit_length())
    if any(level > maximum for level in spectrum.levels):
        raise ArithmeticError("recovered a level exceeding the supplied bound")
    return FiniteProfile(fibers, indicator, spectrum)


def matching_profile(matrix, rows, prefix=()):
    """Exact matchable-column count and permanent-value histogram."""
    rows = tuple(rows)
    return completion_profile(matching_fibers(matrix, rows, prefix),
                              factorial(len(rows)))


def connected_profile(matrix, k, prefix=()):
    """Exact connected-set count and spanning-tree-value histogram."""
    maximum = k ** (k - 2) if k >= 2 else 1  # Cayley's complete-graph bound.
    return completion_profile(connected_fibers(matrix, k, prefix), maximum)

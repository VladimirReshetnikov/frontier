#!/usr/bin/env python3
"""Check the fixed-base carpet encoding using exact integer arithmetic.

Run with Python 3.11 or later. No external packages are needed. The construction
never enumerates the 4**h possible vertical labels. A separate exhaustive check
does so only for two small examples. These tests verify the symbolic encoding,
not the Hausdorff-dimension formula.
"""

from bisect import bisect_right
from collections import Counter, deque
from itertools import accumulate, product


# Four positive integer matrices, indexed by the two horizontal bits.
EXAMPLE = (
    ((5, 7, 4), (1, 2, 3), (3, 8, 1)),
    ((2, 3, 4), (4, 6, 3), (2, 1, 4)),
    ((2, 5, 5), (4, 1, 2), (1, 7, 7)),
    ((2, 2, 2), (2, 1, 2), (7, 2, 4)),
)
LABELS = tuple(product(range(2), range(4)))


def boundary(i):
    return ('row', i)


def build(matrices, h):
    """Return a partial deterministic graph over pairs of base-2, base-4 digits."""
    d = len(matrices[0])
    assert h >= 2 and len(matrices) == 4 and d > 0
    assert all(len(matrix) == d for matrix in matrices)
    assert all(len(row) == d and min(row) > 0 and sum(row) <= 4**h
               for matrix in matrices for row in matrix)
    cuts = [[tuple(accumulate(row)) for row in matrix] for matrix in matrices]

    def free(j, left):
        return ('free', j, left) if left else boundary(j)

    def classify(i, a, prefix, left):
        # The half-open interval of vertical integers with this prefix.
        lo = prefix << (2 * left)
        hi = (prefix + 1) << (2 * left)
        ends = cuts[a][i]
        j = bisect_right(ends, lo)
        if j == d:
            return None
        if hi <= ends[j]:
            return free(j, left)
        assert left > 0 and lo < ends[j] < hi
        return ('cut', i, a, prefix, left)

    def step(state, bit, digit):
        kind = state[0]
        if kind == 'row':
            i = state[1]
            lo = digit << (2 * (h - 1))
            if any(lo < cuts[2 * bit + b][i][-1] for b in (0, 1)):
                return ('first', i, bit, digit)
            return None
        if kind == 'first':
            _, i, first, prefix = state
            return classify(i, 2 * first + bit, 4 * prefix + digit, h - 2)
        if bit != 0:
            return None
        if kind == 'free':
            _, j, left = state
            return free(j, left - 1)
        assert kind == 'cut'
        _, i, a, prefix, left = state
        return classify(i, a, 4 * prefix + digit, left - 1)

    graph = {}
    pending = deque(boundary(i) for i in range(d))
    while pending:
        u = pending.popleft()
        if u in graph:
            continue
        graph[u] = {}
        for b, z in LABELS:
            v = step(u, b, z)
            if v is not None:
                assert (b, z) not in graph[u]
                graph[u][b, z] = v
                pending.append(v)
        assert graph[u], 'dead end'
    # A live ambiguous interval has at least one cut strictly inside it.
    assert len(graph) <= 9*d + (h - 2)*(4*d*d + d)
    return graph


def check_connectivity(graph):
    forward = {u: set(edges.values()) for u, edges in graph.items()}
    backward = {u: set() for u in graph}
    for u, targets in forward.items():
        for v in targets:
            backward[v].add(u)
    for adjacency in (forward, backward):
        reached = set()
        stack = [boundary(0)]
        while stack:
            u = stack.pop()
            if u not in reached:
                reached.add(u)
                stack.extend(adjacency[u])
        assert reached == set(graph), 'not strongly connected'


def check_labels(graph, matrices, h):
    """Exhaust all joint labels, including invalid padding and unused intervals."""
    assert h <= 4
    tested = 0
    for i in range(len(matrices[0])):
        for labels in product(LABELS, repeat=h):
            state = boundary(i)
            for label in labels:
                state = graph[state].get(label)
                if state is None:
                    break
            expected = None
            if all(bit == 0 for bit, _ in labels[2:]):
                a = 2 * labels[0][0] + labels[1][0]
                value = 0
                for _, digit in labels:
                    value = 4 * value + digit
                for j, length in enumerate(matrices[a][i]):
                    if value < length:
                        expected = boundary(j)
                        break
                    value -= length
            assert state == expected, (i, labels, state, expected)
            tested += 1
    return tested


def multiply(a, b):
    return tuple(tuple(sum(x*y for x, y in zip(row, col))
                       for col in zip(*b)) for row in a)


def path_counts(graph, bits, d):
    """Count vertical strings with a prescribed horizontal string, by endpoints."""
    rows = []
    for i in range(d):
        dist = Counter({boundary(i): 1})
        for bit in bits:
            new = Counter()
            for u, count in dist.items():
                for (b, _), v in graph[u].items():
                    if b == bit:
                        new[v] += count
            dist = new
        assert all(u[0] == 'row' for u in dist)
        rows.append(tuple(dist[boundary(j)] for j in range(d)))
    return tuple(rows)


def check_words(graph, matrices, h):
    count = 0
    for length in range(1, 4):
        for word in product(range(4), repeat=length):
            bits = []
            for a in word:
                bits.extend([a // 2, a % 2] + [0] * (h - 2))
            expected = matrices[word[0]]
            for a in word[1:]:
                expected = multiply(expected, matrices[a])
            assert path_counts(graph, bits, len(expected)) == expected, word
            count += 1
    return count


def main():
    for h in (2, 4, 32):
        # The last case has 2**64 possible vertical labels per block.
        factor = 1 if h <= 4 else 4**(h - 2) - 1
        matrices = tuple(tuple(tuple(factor*x for x in row) for row in matrix)
                         for matrix in EXAMPLE)
        graph = build(matrices, h)
        check_connectivity(graph)
        words = check_words(graph, matrices, h)
        print(f'h={h}: {len(graph)} vertices, {sum(map(len, graph.values()))} '
              f'edges, strongly connected, {words} matrix products checked')
        if h <= 4:
            print(f'  {check_labels(graph, matrices, h)} joint labels with '
                  'specified starting row checked exhaustively')


if __name__ == '__main__':
    main()

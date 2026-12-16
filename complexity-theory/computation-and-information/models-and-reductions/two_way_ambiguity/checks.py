#!/usr/bin/env python3
"""Finite checks for the state-complexity paper. Run with Python 3.9+.

No external packages or data files are needed. These tests check finite
instances and constants. The general claims require the proofs in the paper.
"""

from fractions import Fraction
from functools import lru_cache


def check_rates():
    """The bases are rationals. Floating point is used only for display."""
    for base, t, coefficient in [('1.2248', 6, 2), ('1.145', 9, 3), ('1.070', 19, 6)]:
        a = Fraction(base)
        total = sum(a ** (1 - i - j) for i in range(1, t + 1)
                    for j in range(1, t + 1))
        assert total > coefficient * t
        print(f'  {base}, t={t:2d}   sum = {float(total):.9f} > {coefficient * t}')


# Binary relations are tuples of integer bit masks, one mask per source.
# Products are in path order (the leftmost factor acts first).
def image(mask, relation):
    result = 0
    while mask:
        bit = mask & -mask
        result |= relation[bit.bit_length() - 1]
        mask ^= bit
    return result


def product(first, *others):
    value = first
    for other in others:
        value = tuple(image(row, other) for row in value)
    return value


def restrict(m, points):
    return tuple(1 << i if i in points else 0 for i in range(m))


def check_binary(h):
    m = h + 6
    full = (1 << m) - 1
    payload = range(6, m)
    identity = restrict(m, range(m))
    a = identity[1:] + identity[:1]
    rows = list(identity)
    rows[0], rows[1] = rows[1], rows[0]
    rows[-2] = 0
    rows[-1] |= 1 << (m - 3)
    b = tuple(rows)

    # Construct the conjugates using only the two input letters.
    powers = [identity]
    for _ in range(m):
        powers.append(product(powers[-1], a))
    assert powers.pop() == identity
    shift = [product(powers[-i], b, powers[i]) for i in range(m)]
    deletion = []
    for x in range(m):
        bx = shift[(x + 2) % m]
        dx = product(bx, bx)
        expected = list(identity)
        expected[x] = 0
        expected[(x + 1) % m] |= 1 << ((x - 1) % m)
        assert dx == tuple(expected)
        deletion.append(dx)

    # Every singleton can be isolated. In the all-initial, all-final
    # convention this gives a suffix test for each possible live state.
    for i in range(m):
        probe = product(*(deletion[i - j] for j in range(1, m)))
        assert probe == restrict(m, {i})
    if m <= 14:
        # Independently enumerate the reachable subsets using the letters.
        seen, stack = {full}, [full]
        while stack:
            mask = stack.pop()
            for letter in (a, b):
                nxt = image(mask, letter)
                if nxt not in seen:
                    seen.add(nxt)
                    stack.append(nxt)
        assert len(seen) == 1 << m

    e = product(*reversed(deletion[:6]))
    assert e == restrict(m, payload)
    swap = product(e, shift[6], e)
    drop = product(e, deletion[6], e)
    cycle = product(e, *(shift[i] for i in (5, 4, 5, 3, 5, 4)), powers[-1], e)
    add = product(e, shift[5], deletion[6], shift[5], e)
    assert swap == e[:6] + (e[7], e[6]) + e[8:]
    assert drop == restrict(m, range(7, m))
    assert cycle == e[:6] + (e[-1],) + e[6:-1]
    assert add == e[:7] + (e[7] | e[6],) + e[8:]

    # From here, logical coordinates 0,...,h-1 name physical states 6,...,m-1.
    c = [e]
    for _ in range(h):
        c.append(product(c[-1], cycle))
    assert c.pop() == e
    adjacent = [product(c[i], swap, c[-i]) for i in range(h - 1)]

    def transposition(i, j):
        left, right = sorted((i, j))
        path = adjacent[left:right]
        return product(e, *path, *reversed(path[:-1]))

    swaps, drops, probes, additions = {}, [], [], {}
    for i in range(h):
        drops.append(product(c[i], drop, c[-i]))
        assert drops[-1] == restrict(m, set(payload) - {i + 6})
        for j in range(h):
            swaps[i, j] = transposition(i, j)
            expected = list(e)
            expected[i + 6], expected[j + 6] = expected[j + 6], expected[i + 6]
            assert swaps[i, j] == tuple(expected)
    for i in range(h):
        probe = product(e, *(drops[j] for j in range(h) if j != i))
        assert probe == restrict(m, {6 + i})
        probes.append(probe)
    for i in range(h):
        for j in range(h):
            if i == j:
                continue
            # Send j to 0 and then the current position of i to 1.
            first = swaps[j, 0]
            second = swaps[j if i == 0 else i, 1]
            entry = product(first, second, add, second, first)
            expected = list(e)
            expected[6 + i] |= 1 << (6 + j)
            assert entry == tuple(expected)
            assert product(probes[i], entry, probes[j]) == tuple(
                (1 << (6 + j)) if k == 6 + i else 0 for k in range(m))
            additions[i, j] = entry

    # A two-bank compilation also checks the order of the Boolean products.
    # Project to the first bank, copy selected edges into the second, delete
    # the first bank, then swap the two banks.
    if h in (2, 4, 6):
        n = h // 2
        start = product(e, *drops[n:])
        finish = product(e, *drops[:n], *(swaps[i, i + n] for i in range(n)))
        for matrix in range(1 << (n * n)):
            expected = [0] * m
            value = start
            for i in range(n):
                for j in range(n):
                    if matrix & (1 << (i * n + j)):
                        value = product(value, additions[i, n + j])
                        expected[6 + i] |= 1 << (6 + j)
            assert product(value, finish) == tuple(expected)
        print(f'  {n} by {n} matrices verified: {1 << (n * n)}')


# A matching of degree n assigns a mate to each of 2n ports, left then right.
def matchings(n):
    mate = [-1] * (2 * n)

    def generate():
        if -1 not in mate:
            yield tuple(mate)
            return
        i = mate.index(-1)
        for j in range(i + 1, len(mate)):
            if mate[j] == -1:
                mate[i], mate[j] = j, i
                yield from generate()
                mate[i] = mate[j] = -1

    yield from generate()


@lru_cache(maxsize=None)
def glue(a, b):
    """Trace every path from an outer port, ignoring internal circles."""
    n = len(a) // 2
    assert len(a) == len(b)
    answer = []
    for port in range(2 * n):
        side, p = (port >= n), port
        while True:
            p = (a, b)[side][p]
            if (p >= n) == side:
                answer.append(p)
                break
            p = p + n if side else p - n
            side = not side
    return tuple(answer)


def partition(n, *diagrams):
    """Identify like-numbered ports and close all given edges transitively."""
    labels = list(range(n))
    for diagram in diagrams:
        for i, j in enumerate(diagram):
            x, y = labels[i % n], labels[j % n]
            if x != y:
                labels = [x if z == y else z for z in labels]
    return tuple(labels)


def cost(labels):
    return sum(2 * (labels.count(x) // 2) for x in set(labels))


def respects(diagram, labels):
    n = len(labels)
    return all(labels[i % n] == labels[j % n] for i, j in enumerate(diagram))


def rank(diagram):
    n = len(diagram) // 2
    return sum(x >= n for x in diagram[:n])


def check_matchings(n):
    diagrams = list(matchings(n))
    idem = [d for d in diagrams if glue(d, d) == d]
    for a in diagrams:
        pa = partition(n, a)
        assert n - rank(a) <= cost(pa)
        for b in diagrams:
            joint = partition(n, a, b)
            assert cost(joint) <= cost(pa) + cost(partition(n, b))
            assert respects(glue(a, b), joint)

    for e in idem:
        through = [i for i in range(n) if e[i] >= n]
        r = len(through)
        pe = partition(n, e)
        for label in set(pe):
            count = sum(pe[i] == label for i in through)
            assert count == pe.count(label) % 2
        assert cost(pe) == n - r

        # The e-I-e connector uses the right caps and the left caps of e.
        # Its paths are numbered by their through labels. The closed circles
        # have to remain available until the components have been joined.
        keep = through + [e[i] for i in through]

        def compress(d):
            return tuple(keep.index(d[i]) for i in keep)

        reduced = {}
        for a in diagrams:
            d = glue(glue(e, a), e)
            z = compress(d)
            assert rank(z) == rank(d)
            joint = partition(n, e, a)
            projected = tuple(joint[i] for i in through)
            assert cost(projected) <= cost(partition(n, a))
            assert respects(z, projected)
            reduced[d] = z
        assert len(reduced) == len(set(reduced.values()))
        for d, rd in reduced.items():
            for f, rf in reduced.items():
                assert reduced[glue(d, f)] == glue(rd, rf)
    print(f'  degree {n}: {len(diagrams)} matchings, {len(idem)} idempotents')


def main():
    if not __debug__:
        raise SystemExit('Please run without -O or -OO. The checks use assertions.')
    print('Rational inequalities')
    check_rates()
    print('Binary constructions')
    for h in range(2, 25):
        check_binary(h)
    print('  elementary operations: h=2..24; full subset searches: m=8..14')
    print('Matching products, parity and corner projections')
    for n in range(1, 5):
        check_matchings(n)
    print('All finite checks passed.')


if __name__ == '__main__':
    main()

#!/usr/bin/env python3
"""Finite checks for the square-grid reductions. Run with python3 verify.py.

Only the Python standard library is used. Indices are zero-based. The formal
monomial of a permutation is stored as the permutation itself, so no random
substitution or floating-point comparison enters the coefficient checks.
"""

from collections import Counter
from itertools import combinations, permutations, product
from math import factorial, gcd
from typing import NamedTuple


class Record(NamedTuple):
    p: int  # selected edge
    R: int  # row prefix, excluding the present cell
    C: int  # column prefix, excluding the present cell
    r: int  # marker of the row vertex
    c: int  # marker of the column vertex


def records(pi, mark):
    """Generate the proposed witness directly from row and column positions."""
    n = len(pi)
    inverse = [pi.index(j) for j in range(n)]
    return [
        Record(int(pi[i] == j), int(pi[i] < j), int(inverse[j] < i),
               mark[i], mark[j])
        for i in range(n) for j in range(n)
    ]


def local_checks(n, cells):
    """Check each site and horizontal bond without reading any vertical bond."""
    for k, (p, R, C, r, c) in enumerate(cells):
        i, j = divmod(k, n)
        if R + p > 1 or C + p > 1 or ((p or i == j) and r != c):
            return False
        if (k == 0 and r) or (i == 0 and C) or (i == n - 1 and C + p != 1):
            return False
        if j == 0 and R:
            return False
        if j == n - 1:
            if R + p != 1:
                return False
        elif (R + p, r) != (cells[k + 1].R, cells[k + 1].r):
            return False
    return True


def vertical_checks(n, cells):
    return all((a.C + a.p, a.c) == (b.C, b.c)
               for a, b in zip(cells, cells[n:]))


def shifted_checks(n, cells, schedule=None):
    """Propagate one packet per slot and compare on the single marked tick.

    schedule, when supplied, is an entire proposed array of comparison bits.
    Each time row is tested for equality, with its value forced at slot n.
    """
    zero = (0, 0, 0)
    packets = [(x.C + x.p, x.c, int(k == 0)) for k, x in enumerate(cells)]
    ticks = []
    for t in range(n + 2):
        compare = packets[n][2]  # marker at (2,1) in one-based coordinates
        if schedule is not None and any(b != compare for b in schedule[t]):
            return False
        if compare:
            ticks.append(t)
            for x, packet in zip(cells[n:], packets[n:]):
                if (x.C, x.c) != packet[:2]:
                    return False
            packets = [zero] * len(packets)
        else:
            packets = [zero] + packets[:-1]
    return ticks == [n] and all(packet == zero for packet in packets)


def cycle_count(pi):
    seen = set()
    count = 0
    for start in range(len(pi)):
        if start not in seen:
            count += 1
            v = start
            while v not in seen:
                seen.add(v)
                v = pi[v]
    return count


def check_tours(n):
    """Enumerate every permutation and every marking with root bit zero."""
    tours = []
    accepted = 0
    for pi in permutations(range(n)):
        cycles = cycle_count(pi)
        coefficient = 0
        valid = 0
        for tail in product((0, 1), repeat=n - 1):
            mark = (0,) + tail
            # A failing selected-edge test forces this entire term to vanish.
            if any(mark[i] != mark[pi[i]] for i in range(n)):
                continue
            cells = records(pi, mark)
            assert local_checks(n, cells) and vertical_checks(n, cells)
            assert shifted_checks(n, cells)
            parity = sum(r*c*R*C + (k % (n + 1) == 0)*r
                         for k, (p, R, C, r, c) in enumerate(cells))
            sign = (-1)**parity
            marked_cycles = cycles - cycle_count_on_unmarked(pi, mark)
            assert sign == (-1)**marked_cycles
            coefficient += sign
            valid += 1
        assert valid == 2**(cycles - 1)
        assert coefficient == int(cycles == 1)
        accepted += valid
        if coefficient:
            tours.append(pi)
    assert len(tours) == factorial(n - 1)
    assert accepted == factorial(n + 1) // 2
    return tours, accepted


def cycle_count_on_unmarked(pi, mark):
    keep = [i for i, bit in enumerate(mark) if not bit]
    return cycle_count([keep.index(pi[i]) for i in keep])


def check_failures(n):
    """Flip every individual witness bit and perturb the comparison schedule."""
    cells = records(tuple(range(n)), tuple(i % 2 for i in range(n)))
    assert local_checks(n, cells) and shifted_checks(n, cells)
    failures = 0
    for k, x in enumerate(cells):
        for field in Record._fields:
            bad = cells.copy()
            bad[k] = x._replace(**{field: 1 - getattr(x, field)})
            assert shifted_checks(n, bad) == vertical_checks(n, bad)
            assert not (local_checks(n, bad) and shifted_checks(n, bad))
            failures += 1
    # A single column-marker error away from the diagonal passes every
    # horizontal and site test, hence genuinely requires a vertical check.
    bad = cells.copy()
    bad[1] = bad[1]._replace(c=1 - bad[1].c)
    assert local_checks(n, bad) and not shifted_checks(n, bad)
    schedule = [[int(t == n)] * (n*n) for t in range(n + 2)]
    assert shifted_checks(n, cells, schedule)
    for t in range(n + 2):
        for slot in range(n*n):
            schedule[t][slot] ^= 1
            assert not shifted_checks(n, cells, schedule)
            schedule[t][slot] ^= 1
        schedule[t] = [1 - b for b in schedule[t]]
        assert not shifted_checks(n, cells, schedule)
        schedule[t] = [1 - b for b in schedule[t]]
    return failures


def rational_rank(rows):
    """Fraction-free elimination with normalization by the row content."""
    basis = {}
    for row in rows:
        for j in range(len(row)):
            if not row[j]:
                continue
            if j not in basis:
                basis[j] = row
                break
            pivot = basis[j]
            row = [pivot[j]*x - row[j]*y for x, y in zip(row, pivot)]
            content = 0
            for x in row:
                content = gcd(content, x)
            if content > 1:
                row = [x // content for x in row]
    return len(basis)


def check_dimensions(n, tours):
    edges = [(i, j) for i in range(n) for j in range(n) if i != j]
    # The deleted-edge monomial determines the differentiated variable.
    deleted = {}
    for pi in tours:
        arcs = frozenset(enumerate(pi))
        for edge in arcs:
            sub = arcs - {edge}
            assert deleted.setdefault(sub, edge) == edge
    assert set(deleted.values()) == set(edges)
    # A separate check of the rational affine hull of tour incidence vectors.
    dim = rational_rank(([1] + [int(pi[i] == j) for i, j in edges]
                         for pi in tours)) - 1
    assert dim == max(0, n*n - 3*n + 1)
    return len(edges), dim


def check_endpoints(n, tours):
    """Check all S,T of equal proper nonzero size, including empty blocks."""
    checked = 0
    for k in range(1, n):
        sets = [frozenset(s) for s in combinations(range(n), k)]
        for S in sets:
            counts = Counter(frozenset(pi[i] for i in S) for pi in tours)
            for T in sets:
                expected = len(S - T) * factorial(k - 1) * factorial(n - k - 1)
                assert counts[T] == expected
                checked += 1
    return checked


def check_paths():
    """Direct spin sums for two-terminal paths over several prime fields."""
    checked = 0
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23):
        def inv(x):
            assert x % p
            return pow(x, p - 2, p)

        for q in range(p):
            if q == 1:
                continue
            B = ((1, 1), (1, q))

            def contract(weights):
                def entry(i, j):
                    total = 0
                    for bits in product((0, 1), repeat=len(weights)):
                        w = 1
                        for bit, z in zip(bits, weights):
                            if bit:
                                w *= z
                        for a, b in zip((i,) + bits, bits + (j,)):
                            w *= B[a][b]
                        total += w
                    return total % p
                return [[entry(i, j) for j in (0, 1)] for i in (0, 1)]

            if q == 0:
                eq = contract([-1]*5)
                nand = contract([-1]*3)
            elif q != p - 1:
                eq = contract([-inv(q)])
                nand = contract([-inv(q*q)])
            else:
                ys = [y for y in range(2, p - 1) if (y*y + 1) % p]
                if not ys:
                    assert p in (3, 5)
                    continue
                y = ys[0]
                (a, b), (c, d) = contract([y])
                assert a*b*c*d % p
                r = a*d*inv(b*c) % p
                assert r not in (0, 1, p - 1)
                correction = a*a*inv(b*c) % p
                eq = contract([y, -correction*inv(r), y])
                nand = contract([y, -correction*inv(r*r), y])
            # Round-trip each endpoint signature by absorbing the diagonal
            # corrections as unary weights, then restoring the raw values.
            for raw, left, right, target in (
                (eq, [inv(eq[0][0]), inv(eq[1][1])], [1, 1],
                 [[1, 0], [0, 1]]),
                (nand, [inv(nand[0][0]), inv(nand[1][0])],
                 [1, nand[0][0]*inv(nand[0][1])], [[1, 1], [1, 0]]),
            ):
                for i, j in product((0, 1), repeat=2):
                    scale = left[i]*right[j]
                    assert raw[i][j]*scale % p == target[i][j]
                    assert target[i][j]*inv(scale) % p == raw[i][j]
            checked += 1
    return checked


def check_ising():
    """Exact rational tests for a weak positive interaction on a 3 by 3 square."""
    from fractions import Fraction as F
    b = F(9, 10)
    # Evaluate the partition polynomial and the center numerator together.
    def evaluate(x):
        num = den = F(0)
        for state in product((0, 1), repeat=9):
            term = F(1)
            for v, bit in enumerate(state):
                i, j = divmod(v, 3)
                if bit:
                    term *= x[j] if i == 0 else F(13 + v, 13)
                if j and bit != state[v-1]:
                    term *= b
                if i and bit != state[v-3]:
                    term *= b
            den += term
            num += term * state[4]
        return den, num / den

    x = [F(1)] * 3
    initial, center = evaluate(x)
    z = initial
    for j, target in enumerate([F(1, 3), F(7, 4), F(11, 6)]):
        u, w = x[j], F(5, 2)
        a = evaluate(x)[1]
        x[j] = w
        mid = evaluate(x)[1]
        x[j] = target
        actual, now = evaluate(x)
        z *= ((a - mid) / (u - w)) / ((now - mid) / (target - w))
        assert z == actual
        assert abs(now - center) <= F(4, 19)

    # Odd and even sides, including truncated white stars at the boundary.
    for side in (3, 4):
        points = list(product(range(side), repeat=2))
        corners = [v for v in points if not (v[0] % 2 or v[1] % 2)]
        white = [v for v in points if sum(v) % 2]
        neighbors = {v: [u for u in points if sum(abs(a-b)
                      for a, b in zip(u, v)) == 1] for v in white}
        for word in product((0, 1), repeat=len(corners)):
            spin = dict(zip(corners, word))
            full = sum(b**sum(bit != spin.get(u, 0)
                        for v, bit in zip(white, bits) for u in neighbors[v])
                       for bits in product((0, 1), repeat=len(white)))
            reduced = F(1)
            for v in white:
                live = [spin[u] for u in neighbors[v] if u in spin]
                d = len(neighbors[v]) - len(live)
                assert len(live) <= 2
                if len(live) == 2:
                    # M diag(1,b^d) M^T for M = ((1,b),(b,1)).
                    g = ((1 + b**(d+2), b + b**(d+1)),
                         (b + b**(d+1), b*b + b**d))
                    reduced *= g[live[0]][live[1]]
                else:
                    reduced *= b**sum(live) + b**(d + len(live) - sum(live))
            assert reduced == full


def binary_hull(n, tours):
    """Compute affine dimension over F_2 using integer bit operations."""
    basis = {}
    for pi in tours:
        x = (1 << (n*n)) | sum(1 << (i*n+j) for i, j in enumerate(pi))
        while x:
            pivot = x.bit_length() - 1
            if pivot not in basis:
                basis[pivot] = x
                break
            x ^= basis[pivot]
    return len(basis) - 1


def main():
    if not __debug__:
        raise RuntimeError("Run without the -O flag to enable all assertions.")
    print(" n   markings   valid   tours   flips   variables    Q   F2   endpoint pairs")
    for n in range(2, 8):
        tours, valid = check_tours(n)
        flips = check_failures(n)
        variables, hull = check_dimensions(n, tours)
        f2 = binary_hull(n, tours)
        # At n=4 the sum of the six augmented rows vanishes modulo two.
        assert f2 == (4 if n == 4 else hull)
        pairs = check_endpoints(n, tours)
        print(f"{n:2} {factorial(n)*2**(n-1):10} {valid:7} {len(tours):7}"
              f" {flips:7} {variables:11} {hull:4} {f2:4} {pairs:16}")
    print(f"Verified both path signatures in {check_paths()} prime-field cases.")
    check_ising()
    print("Verified the marginal reconstruction and checkerboard contraction.")
    print("All finite checks passed.")


if __name__ == "__main__":
    main()

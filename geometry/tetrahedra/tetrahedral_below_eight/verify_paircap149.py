#!/usr/bin/env python3
"""Exact three-depth proof for theta=149/100.

Uses only Python integers. The box endpoints represent real intervals; points
are not restricted to the endpoint grid. The proof uses separate affinity in
the four rows, and enumerates the vertices of each row polygon.
"""
from itertools import product
from time import monotonic

TN, TD = 149, 100
BITS = 24
Q = 1 << BITS
NODES = LEAVES = EMPTY = MAX_DEPTH = 0
START = monotonic()


def ceildiv(n, d):
    assert d > 0
    return -((-n) // d)


def contract(box):
    """Necessary consequences of a0>=a1>=a2>=a3>=0 and sum a=2."""
    a = [list(pair) for pair in box]
    for _ in range(5):
        for x in a:
            x[0] = max(x[0], 0)
            x[1] = min(x[1], 2 * Q)
            if x[0] > x[1]:
                return None
        for i in range(3):
            a[i][0] = max(a[i][0], a[i + 1][0])
            a[i + 1][1] = min(a[i + 1][1], a[i][1])
        for i in range(4):
            sl = sum(a[j][0] for j in range(4) if j != i)
            sh = sum(a[j][1] for j in range(4) if j != i)
            a[i][0] = max(a[i][0], 2 * Q - sh)
            a[i][1] = min(a[i][1], 2 * Q - sl)
        for lo, hi in a:
            if lo > hi:
                return None
            # 1+a_i = sum xi_ij <= 3 theta/(1+a_i).
            if TD * (Q + lo) ** 2 > 3 * TN * Q ** 2:
                return None
    return a


def row_vertices(a, i):
    """Lower bounds on every possible row vertex over this depth box.

    The row has sum three and bounds
    max(0,1+a_i+a_j-theta) <= Y_ij <= min(1,theta/(1+a_i))+a_j.
    At a vertex two coordinates are at their lower or upper bounds. Every such
    description is considered, and discarded only when interval bounds prove
    it cannot be feasible anywhere in the box.
    """
    u_lo = min(Q, (TN * Q * Q) // (TD * (Q + a[i][1])))
    u_hi = min(Q, ceildiv(TN * Q * Q, TD * (Q + a[i][0])))
    ids = [j for j in range(4) if j != i]
    const_lo = ((TD - TN) * Q) // TD
    const_hi = ceildiv((TD - TN) * Q, TD)
    lower = [(max(0, a[i][0] + a[j][0] + const_lo),
              max(0, a[i][1] + a[j][1] + const_hi)) for j in ids]
    upper = [(u_lo + a[j][0], u_hi + a[j][1]) for j in ids]
    rows = []
    for j in range(3):
        for k in range(j + 1, 3):
            ell = 3 - j - k
            for sj, sk in product((0, 1), repeat=2):
                x = upper[j] if sj else lower[j]
                y = upper[k] if sk else lower[k]
                rlo, rhi = 3 * Q - x[1] - y[1], 3 * Q - x[0] - y[0]
                if rhi < lower[ell][0] or rlo > upper[ell][1]:
                    continue
                rlo = max(rlo, lower[ell][0])
                rhi = min(rhi, upper[ell][1])
                if rlo > rhi:
                    continue
                row = [0] * 4
                row[ids[j]] = x[0]
                row[ids[k]] = y[0]
                row[ids[ell]] = rlo
                rows.append(tuple(row))
    return rows


def prove(a):
    rows = [row_vertices(a, i) for i in range(4)]
    if any(not row for row in rows):
        return True  # A nonempty bounded polygon would have a vertex.
    w = [max(0, Q - hi) for lo, hi in a]
    wsum_hi = 2 * Q + max(0, a[0][1] - Q)
    target = TN * wsum_hi * Q ** 3
    # Evaluate the same positive-coefficient polynomial as the direct C++
    # enumeration, grouping its terms linear in the fourth row.
    for x in rows[0]:
        for y in rows[1]:
            for z in rows[2]:
                base = w[3] * (x[1] * y[2] * z[0] + x[2] * y[0] * z[1])
                c0 = w[2] * x[1] * y[3] + w[1] * x[2] * z[3]
                c1 = w[2] * x[3] * y[0] + w[0] * y[2] * z[3]
                c2 = w[1] * x[3] * z[0] + w[0] * y[3] * z[1]
                for t in rows[3]:
                    lower = base + c0 * t[0] + c1 * t[1] + c2 * t[2]
                    if TD * lower < target:
                        return False
    return True


def visit(box, depth=0):
    global NODES, LEAVES, EMPTY, MAX_DEPTH
    NODES += 1
    MAX_DEPTH = max(MAX_DEPTH, depth)
    a = contract(box)
    if a is None:
        EMPTY += 1
        return
    if prove(a):
        LEAVES += 1
        return
    if depth >= 80:
        raise ArithmeticError("Depth limit reached without a proof")
    # Only the first three depths are subdivided; the fourth is determined
    # by sum a_i=2 and is enclosed by interval contraction.
    i = max(range(3), key=lambda j: a[j][1] - a[j][0])
    midpoint = (a[i][0] + a[i][1]) // 2
    if not a[i][0] < midpoint < a[i][1]:
        raise ArithmeticError("Endpoint resolution exhausted without a proof")
    left = [pair[:] for pair in a]
    right = [pair[:] for pair in a]
    left[i][1] = midpoint
    right[i][0] = midpoint
    visit(left, depth + 1)
    visit(right, depth + 1)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without Python -O")
    visit([(0, 2 * Q)] * 4)
    assert NODES == 2 * (LEAVES + EMPTY) - 1
    print("Threshold theta: %d/%d" % (TN, TD))
    print("Endpoint denominator: 2^%d" % BITS)
    print("Nodes:", NODES, "Proof leaves:", LEAVES, "Empty leaves:", EMPTY)
    print("Maximum subdivision depth:", MAX_DEPTH)
    print("Upper bound: 9*(100/149)^(1/3)")
    print("Decimal display only:", 9 * (100 / 149) ** (1 / 3))
    print("Elapsed seconds: %.3f" % (monotonic() - START))
    print("ALL EXACT CHECKS PASSED")

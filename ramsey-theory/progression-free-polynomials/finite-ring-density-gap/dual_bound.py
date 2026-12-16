#!/usr/bin/env python3
"""Disjoint progressions in smooth dual-number fibers over F2."""

from fractions import Fraction


def multiply(a, b):
    """Bit-polynomial multiplication in F2[x]."""
    value = 0
    while a:
        if a & 1:
            value ^= b
        a >>= 1
        b <<= 1
    return value


def divisible_by_square(f, square):
    while f.bit_length() >= square.bit_length():
        f ^= square << (f.bit_length() - square.bit_length())
    return f == 0


def dual_multiply(f, r):
    s, v = f
    a, c = r
    return multiply(a, s), multiply(a, v) ^ multiply(c, s)


def x_order(f):
    # All nonzero values below have degree at most 8.
    return (f & -f).bit_length() - 1 if f else 100


def verify_width(w):
    bound = 2 << w
    smooth = {1}
    for s in range(1, bound):
        if s in smooth:
            for a in (2, 3):
                t = multiply(a, s)
                if t < bound:
                    smooth.add(t)
    vertices = {(s, v) for s in smooth for v in range(bound)}
    starts = sorted(f for f in vertices if max(f) < bound // 4)
    initial = sum(min(x_order(s), x_order(v)) % 3 == 0 for s, v in starts)
    starts.sort(key=lambda f: (-f[0].bit_length(), -max(f).bit_length()))

    # Prefer middles outside the lower ball and indivisible by either
    # linear square. Ties use the order of a and then c in the loops.
    used = set()
    count = 0
    for f in starts:
        if f in used:
            continue
        best = None
        for a in (2, 3):
            for c in range(bound >> (f[0].bit_length() - 1)):
                r = (a, c)
                middle = dual_multiply(f, r)
                end = dual_multiply(middle, r)
                assert middle in vertices and end in vertices
                if middle in used or end in used:
                    continue
                square_multiple = any(
                    all(divisible_by_square(t, square) for t in middle)
                    for square in (4, 5)
                )
                score = (max(middle) < bound // 4, square_multiple)
                if best is None or score < best[0]:
                    best = (score, r)
        if best is not None:
            r = best[1]
            middle = dual_multiply(f, r)
            end = dual_multiply(middle, r)
            triple = {f, middle, end}
            assert len(triple) == 3 and not triple & used
            used.update(triple)
            count += 1
    assert len(used) == 3 * count
    return len(vertices), initial, count


if __name__ == '__main__':
    gain = Fraction(0)
    print('width  vertices  original  replacement')
    for width in range(3, 9):
        vertices, original, replacement = verify_width(width)
        print(f'{width:5} {vertices:9} {original:9} {replacement:12}')
        gain += Fraction(replacement - original, 16 * 4**width)
    assert gain == Fraction(4153, 524288)
    print('new upper bound', Fraction(20, 21) - gain)

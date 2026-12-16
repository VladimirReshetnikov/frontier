"""Verify positive contiguous Toeplitz minors with exact integers at c=3/4.

Run with Python 3.8+. The factor 2^m clears all denominators without
changing signs. The threshold search uses only multiplication by 1+z.
"""
from itertools import permutations
from math import prod


def next_row(row):
    return [x + y for x, y in zip([0] + row, row + [0])]


def minors(row, height):
    """Use adjacent determinant condensation while lower orders are positive."""
    if min(row) <= 0:
        return False
    lower, previous = [1] * len(row), row
    for _ in range(2, height + 1):
        current = []
        padded = [0] + previous + [0]
        for i, (left, middle, right) in enumerate(zip(padded, padded[1:], padded[2:])):
            numerator = middle * middle - left * right
            entry, remainder = divmod(numerator, lower[i])
            assert remainder == 0
            if entry <= 0:
                return False
            current.append(entry)
        lower, previous = previous, current
    return True


def row_power(m):
    row = [1]
    for _ in range(m):
        row = [2*x - 3*y + 2*z for x, y, z in
               zip(row + [0, 0], [0] + row + [0], [0, 0] + row)]
    return row


def threshold_row(m, height):
    row = row_power(m)
    r = 0
    values = []
    for h in range(1, height+1):
        while not minors(row, h):
            row = next_row(row)
            r += 1
        values.append(r)
    return values


def direct_minors(row, height):
    for h in range(1, height + 1):
        perms = [(perm, (-1) ** sum(perm[i] > perm[j] for i in range(h) for j in range(i+1,h)))
                 for perm in permutations(range(h))]
        for k in range(len(row)):
            def coefficient(i):
                return row[i] if 0 <= i < len(row) else 0
            if sum(sign*prod(coefficient(k+i-perm[i]) for i in range(h))
                   for perm, sign in perms) <= 0:
                return False
    return True


if __name__ == "__main__":
    for m in (1, 2, 3):
        row = row_power(m)
        for r in range(36):
            for h in (1,2,3,4):
                assert direct_minors(row,h) == minors(row,h)
            row = next_row(row)
    print("Exact contiguous-minor thresholds at c=3/4")
    print(" m   M1   M2   M3   M4")
    for m in (1,2,5,10,20,40,80):
        print(f"{m:2}", *(f"{r:4}" for r in threshold_row(m,4)))

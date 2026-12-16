#!/usr/bin/env python3
"""Deterministic finite checks of ingredients in the minimum-distance proof.

Run: python3 check_distance.py
Only the Python 3.10+ standard library is required. Truth tables are packed
as integers; bit x of a table is its value at the point numbered x.
"""

from collections import Counter
from itertools import combinations


def polynomial_tables(k, degree):
    """Enumerate each polynomial with zero constant coefficient by its table."""
    tables = [0]
    for d in range(1, degree + 1):
        for variables in combinations(range(k), d):
            mask = sum(1 << i for i in variables)
            monomial = sum(1 << x for x in range(1 << k) if x & mask == mask)
            tables += [f ^ monomial for f in tables]
    if len(set(tables)) != len(tables) or any(f & 1 for f in tables):
        raise ArithmeticError("anchored polynomial enumeration failed")
    return tables


def cubic_weights():
    k, r = 4, 3
    tables = polynomial_tables(k, r)
    weights = Counter(f.bit_count() for f in tables if f)
    minimum = min(weights)
    if minimum != 2**(k-r) or weights[minimum] != 105:
        raise ArithmeticError("incorrect cubic minimum or multiplicity")
    print(f"Anchored cubics on F_2^{k}: {len(tables)} polynomials.")
    print(f"Minimum nonzero weight {minimum}/{2**k}; attained {weights[minimum]} times.")
    print("Counts of nonzero words by weight:",
          ", ".join(f"{w}:{weights[w]}" for w in sorted(weights)))


def pair_transform():
    k, r = 3, 3
    tables = polynomial_tables(k, r)
    size = 1 << k
    all_bits = (1 << size) - 1
    # Integer Walsh sums size*b(f). Orthogonality predicts four times the
    # joint cell size from the three nonconstant Walsh sums and size.
    walsh = {f: size-2*f.bit_count() for f in tables}
    checked = 0
    for f in tables:
        for g in tables:
            for a in (0, 1):
                for b in (0, 1):
                    meet = (f if a else f ^ all_bits) & (g if b else g ^ all_bits)
                    prediction = (size + (-1)**a*walsh[f] + (-1)**b*walsh[g]
                                  + (-1)**(a+b)*walsh[f ^ g])
                    if 4*meet.bit_count() != prediction:
                        raise ArithmeticError("joint-cell Fourier identity failed")
                    checked += 1
    print(f"Pair Fourier identity: {checked} exact cell counts across "
          f"{len(tables)**2} ordered polynomial pairs.")


def bilinear_tables():
    a, b = 3, 4
    total = 1 << (a+b)
    by_rank = Counter()
    for matrix in range(1 << (a*b)):
        rows = [(matrix >> (i*b)) & ((1 << b) - 1) for i in range(a)]
        # Rank from elimination; the weight below is evaluated separately.
        pivots = {}
        for row in rows:
            while row:
                column = row.bit_length()-1
                if column not in pivots:
                    pivots[column] = row
                    break
                row ^= pivots[column]
        rank = len(pivots)
        one_count = 0
        for x in range(1 << a):
            xA = 0
            for i, row in enumerate(rows):
                if x & (1 << i):
                    xA ^= row
            one_count += sum((xA & y).bit_count() % 2 for y in range(1 << b))
        if (total-2*one_count)*(1 << rank) != total:
            raise ArithmeticError("bilinear bias differs from 2^(-rank)")
        by_rank[rank] += 1
    print(f"Bilinear bias identity: all {1 << (a*b)} binary {a}-by-{b} matrices; "
          f"weights counted over {total} pairs per matrix.")
    print("Matrix counts by rank:", ", ".join(f"{j}:{by_rank[j]}" for j in sorted(by_rank)))


if __name__ == "__main__":
    cubic_weights()
    pair_transform()
    bilinear_tables()
    print("PASS")

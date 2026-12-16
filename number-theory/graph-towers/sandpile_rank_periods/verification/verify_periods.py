#!/usr/bin/env python3
"""Exact checks for Cartesian products of the two voltage cycles.

Run with Python 3.8 or later: python3 verify_periods.py
All ranks and polynomial coefficients are computed over the indicated prime
field. The two axis directions and every repeated edge retain their labels.
"""
from math import comb


def steps(p, t):
    if p == 2:
        return [1, 1+2**(t+1)]
    return [1 + b * p**t for b in list(range(p-1)) + [p]]


def symbol_order(p, t):
    return 2*(2**t+1) if p == 2 else p**t+1


def add_mod_three(x, y):
    """Add two ternary vectors, represented by masks for ones and twos."""
    a, b = x
    c, d = y
    empty_x = ~(a | b)
    empty_y = ~(c | d)
    return ((a & empty_y) | (c & empty_x) | (b & d),
            (b & empty_y) | (d & empty_x) | (a & c))


def primal_nullity(p, t, n):
    """Gaussian elimination on the actual full graph Laplacian over F_2 or F_3."""
    assert p in (2, 3)
    q = p**n
    offsets = steps(p, t)
    pivots = {}
    for x in range(q):
        for y in range(q):
            vertex = q*x + y
            entries = {vertex: 4*len(offsets)}
            for s in offsets:
                for delta in [-s, s]:
                    for target in [q*((x+delta) % q) + y, q*x + (y+delta) % q]:
                        entries[target] = entries.get(target, 0) - 1
            if p == 2:
                row_bits = sum(1 << j for j, val in entries.items() if val % 2)
                while row_bits:
                    first = row_bits & -row_bits
                    if first not in pivots:
                        pivots[first] = row_bits
                        break
                    row_bits ^= pivots[first]
                continue
            row = tuple(sum(1 << j for j, val in entries.items() if val % p == r)
                        for r in [1, 2])
            while row != (0, 0):
                occupied = row[0] | row[1]
                first = occupied & -occupied
                if first not in pivots:
                    pivots[first] = row if first & row[0] else row[::-1]
                    break
                # Pivots are normalized to 1.  Negating a row swaps its masks.
                pivot = pivots[first]
                row = add_mod_three(row, pivot[::-1] if first & row[0] else pivot)
    return q*q - len(pivots)


def lucas(a, b, p):
    """Coefficient of u^b in (1+u)^a, from (1+u)^p=1+u^p."""
    value = 1
    while b:
        a, ad = divmod(a, p)
        b, bd = divmod(b, p)
        if bd > ad:
            return 0
        value = value * comb(ad, bd) % p
    return value


def algebraic_nullity(p, t, n):
    """Use the input voltages to obtain the truncated one-variable order.

    Multiplication by a polynomial of order h on F_p[u]/u^q has chains
    starting at u^i, 0 <= i < h. The two-axis cokernel on a pair of chains
    of lengths a,b has dimension min(a,b), by setting their shifts opposite.
    """
    q = p**n
    exponents = [e % q for s in steps(p, t) for e in (s, -s)]
    h = q
    for k in range(1, q):
        if sum(lucas(e, k, p) for e in exponents) % p:
            h = k
            break
    multiplicity = {}
    for i in range(h):
        length = 1 + (q-1-i)//h
        multiplicity[length] = multiplicity.get(length, 0) + 1
    return sum(ma*mb*min(a, b) for a, ma in multiplicity.items()
               for b, mb in multiplicity.items())


def prediction(p, t, n):
    q = p**n
    d = symbol_order(p, t)
    r = q % d
    return d*q - r*(d-r)


def main():
    print("Actual graph elimination (p-rank = nullity - 1)")
    print(" p  t  n   q   vertices   nullity   p-rank")
    for p, levels in [(2, [1, 2, 3, 4, 5]), (3, [1, 2, 3])]:
        for t in [1, 2, 3]:
            for n in levels:
                q = p**n
                nullity = primal_nullity(p, t, n)
                assert nullity == algebraic_nullity(p, t, n) == prediction(p, t, n)
                print(f"{p:2} {t:2} {n:2} {q:3} {q*q:10} {nullity:9} {nullity-1:8}")

    print("\nTruncated-polynomial checks from the original voltages")
    print(" p  t   n      q        p-rank       d*q-nullity")
    for p, t in [(2, 1), (2, 2), (2, 3), (3, 1), (3, 2), (3, 3), (5, 3), (7, 2)]:
        corrections = []
        d = symbol_order(p, t)
        for n in range(1, 2*t + 2):
            q = p**n
            nullity = algebraic_nullity(p, t, n)
            assert nullity == prediction(p, t, n)
            corrections.append(d*q-nullity)
            print(f"{p:2} {t:2} {n:3} {q:6} {nullity-1:13} {corrections[-1]:17}")
        assert corrections[t:] == corrections[:-t]
        for s in range(1, t):
            assert any(corrections[j] != corrections[(j+s) % t] for j in range(t))
    print("\nAll comparisons passed.")


if __name__ == "__main__":
    main()

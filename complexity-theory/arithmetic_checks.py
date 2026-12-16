"""Finite checks for studies 275–279 and 317. Run with Python 3.10+."""

from fractions import Fraction as F
from itertools import product
from math import isqrt
from random import Random


def balanced(columns, prime):
    """Find a projective dependency by searching two lists of products."""
    def total(vectors, coefficients):
        return tuple(sum(x * c for x, c in zip(row, coefficients)) % prime
                     for row in zip(*vectors))

    for pivot, column in enumerate(columns):
        trailing = columns[pivot + 1:]
        half, odd = divmod(len(trailing), 2)
        width = isqrt(prime - 1) + 1 if odd else 1
        rows = (prime + width - 1) // width if odd else 1
        extra = trailing[-1] if odd else (0,) * len(column)
        left = trailing[:half] + [extra]
        right = trailing[half:2 * half] + [extra]
        grid = list(product(range(prime), repeat=half))
        table = {total(left, part + (u,)): (part, u)
                 for part in grid for u in range(width)}
        for part in grid:
            for v in range(rows):
                value = total(right, part + (width * v,))
                key = tuple((-a - b) % prime for a, b in zip(column, value))
                if key in table:
                    prefix, u = table[key]
                    end = ((u + width * v) % prime,) if odd else ()
                    witness = (0,) * pivot + (1,) + prefix + part + end
                    assert any(witness) and not any(total(columns, witness))
                    return witness
    return None


def check_search():
    rng = Random(275)
    cases = 0
    for p in (3, 5, 7, 11):
        for size in range(1, 6):
            for _ in range(12):
                n = rng.randrange(1, size + 2)
                cols = [tuple(rng.randrange(p) for _ in range(n))
                        for _ in range(size)]
                # Independently eliminate coordinates over the prime field.
                rows = [list(col) for col in cols]
                rank = 0
                for k in range(n):
                    j = next((i for i in range(rank, size) if rows[i][k]), None)
                    if j is None:
                        continue
                    rows[j], rows[rank] = rows[rank], rows[j]
                    pivot = rows[rank]
                    for i in range(rank + 1, size):
                        t = rows[i][k] * pow(pivot[k], -1, p)
                        rows[i] = [(a - t * b) % p for a, b in zip(rows[i], pivot)]
                    rank += 1
                assert bool(balanced(cols, p)) == (rank < size)
                cases += 1
    return cases


def check_intervals():
    # At -19 the reduced form (1,1,5) is unique and 2 is inert.
    forms = [(a, b, (b*b + 19) // (4*a))
             for a in range(1, isqrt(19 // 3) + 1) for b in range(-a, a + 1)
             if (b*b + 19) % (4*a) == 0 and b != -a]
    assert forms == [(1, 1, 5)] and -19 % 8 == 5
    cases = 0
    for order in range(1, 40):
        for h in range(order, 121, order):
            for count in range(1, order+1):
                for start in range(h-count+1, h+1):
                    candidates = range(start, start+count)
                    assert [x for x in candidates if x % order == 0] == [h]
                    cases += 1
    return cases


def check_reset():
    # The deterministic automaton accepts exactly the binary word 01.
    states = 4
    d = 2 * states
    transitions = ((1, 3, 3, 3), (3, 2, 3, 3))
    sign = (0, 0, 1, 0, 0, 0, -1, 0)
    cases = 0
    for a in (0, 1, 9, 64):
        eta = F(1, 2**a)
        gamma = eta / (4*d)
        t = eta / 4
        base = (1 - gamma) / d
        reset = [base + gamma * (i == 0) for i in range(d)]
        matrices = [
            [[base + gamma * (j == states * (i // states) + rule[i % states])
              for j in range(d)] for i in range(d)] for rule in transitions
        ]
        matrices.extend([[(1 + s*t*x) * y for y in reset] for x in sign]
                        for s in (1, -1))
        for i in range(d):
            assert sum(sum(m[i]) for m in matrices) == 4
            assert all(abs(d*x - 1) <= eta for m in matrices for x in m[i])
        for length in range(5):
            for word in product((0, 1), repeat=length):
                row = reset
                for bit in word:
                    row = [sum(x*y for x, y in zip(row, col))
                           for col in zip(*matrices[bit])]
                for s, matrix in zip((1, -1), matrices[2:]):
                    observed = sum(x * sum(r) for x, r in zip(row, matrix))
                    assert observed == 1 + s*t*gamma**3 * (word == (0, 1))
                    cases += 1
    return cases


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions remain enabled.")
    print("Balanced searches", check_search())
    print("Intervals", check_intervals())
    print("Signed reset probabilities", check_reset())

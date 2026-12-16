"""Exact finite checks for the simultaneous shell weights (Python 3.9+).

The first example and its three nonzero coefficients are from K. Zhang,
shells.tex. The second test derives its own coefficients by exact rational
elimination on a full small test set. The proof in Appendix B avoids full
enumeration of the residue set for growing dimension.
"""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from math import isqrt


def shell_counts(a, m):
    q = a*a + 1
    cutoff = m*(4*q)**2//12
    terms = [defaultdict(int) for _ in range(q)]
    for r in range(-isqrt(cutoff), isqrt(cutoff)+1):
        s = isqrt(cutoff-r*r)
        for v in range(-s, s+1):
            terms[(r+a*v) % q][r*r+v*v] += 1
    for residue in product(range(q), repeat=m):
        ways = {0: 1}
        for b in residue:
            nxt = defaultdict(int)
            for i, x in ways.items():
                for j, y in terms[b].items():
                    if i+j <= cutoff:
                        nxt[i+j] += x*y
            ways = nxt
        yield residue, dict(ways)


def solve(rows):
    basis = {}
    for _, values in rows:
        row = {k: Q(v) for k, v in values.items()}
        rhs = Q(1)
        while row:
            pivot = min(row)
            c = row[pivot]
            if pivot not in basis:
                basis[pivot] = ({k: v/c for k, v in row.items()}, rhs/c)
                break
            old, target = basis[pivot]
            rhs -= c*target
            for k, v in old.items():
                entry = row.get(k, 0) - c*v
                if entry:
                    row[k] = entry
                else:
                    row.pop(k, None)
        else:
            if rhs:
                raise ArithmeticError("inconsistent truncated theta vectors")
    solution = {}
    for k in sorted(basis, reverse=True):
        row, target = basis[k]
        solution[k] = target - sum(v*solution.get(j, 0) for j,v in row.items())
    return {k: v for k, v in solution.items() if v}


def check(a, m, weights=None):
    rows = list(shell_counts(a, m))
    if weights is None:
        weights = solve(rows)
    for residue, values in rows:
        if sum(c * values.get(k, 0) for k, c in weights.items()) != 1:
            raise ArithmeticError(f"bad weights for {residue}")
    print(f"q={a*a+1}, m={m}, {len(weights)} nonzero weights, "
          f"all {len(rows)} residues passed")


if __name__ == '__main__':
    check(2, 2, {0: 1, 2: -15, 66: Q(1, 3)})
    check(4, 2)

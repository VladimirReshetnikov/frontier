"""Finite checks for selector parity and the clause-audit bimatrix game.

Run with Python 3, standard library only. Signed integers denote literals.
Enumerate every extension of the generated CNFs, and check every pure
deviation from the anchor and both proposed profiles for each assignment.
These checks neither prove the asymptotic bounds nor rule out other equilibria.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement, product


def instances():
    # All one- and two-clause multisets on three variables with nonempty
    # clauses and at most one occurrence of each variable per clause.
    clauses = [tuple(i * s for i, s in enumerate(signs, 1) if s)
               for signs in product((-1, 0, 1), repeat=3) if any(signs)]
    for m in (1, 2):
        for formula in combinations_with_replacement(clauses, m):
            yield 3, formula
    yield 3, ((1, -1), (2, 2), (-3,))     # tautology and repeated literal
    yield 4, ((1, 2, -3, 4), (-4, 3), (-1,), (2,))
    yield 5, ((1, 2, 3, 4, 5), (-1, -2, -3, -4, -5))
    yield 6, ((1,), (2,), (3,), (-1, -2, -3))  # unsatisfiable, unused bits
    # Outside the game's input domain. Still valid for the counting identity.
    yield 0, ()
    yield 0, ((),)
    yield 3, ()
    yield 3, ((), (1,), (-2,))


def selector_cnf(n, formula, odd):
    """Variables are the original n bits, m selectors, then p_0 through p_m."""
    p = n + len(formula) + 1
    clauses = [(-p,)]
    for y, clause in enumerate(formula, n + 1):
        clauses.extend((-y, -lit) for lit in clause)
        t = p + 1  # t iff p XOR y, excluding the four forbidden triples
        clauses.extend(((p, y, -t), (p, -y, t), (-p, y, t), (-p, -y, -t)))
        p = t
    clauses.append((p if odd else -p,))
    return p, clauses


def parity_counts(n, formula, odd):
    size, clauses = selector_cnf(n, formula, odd)
    assert all(1 <= len(c) <= 3 for c in clauses)
    counts = Counter()
    for bits in product((0, 1), repeat=size):
        if all(any(bits[abs(lit)-1] == (lit > 0) for lit in c) for c in clauses):
            counts[bits[:n]] += 1
    return counts


def game(n, formula):
    """Paired payoffs in literal, auditor (dummy row), floor, anchor order."""
    literals = tuple(lit for i in range(1, n + 1) for lit in (-i, i))
    size = 2*n + len(formula) + 2
    pay = [[(0, 0)] * size for _ in range(size)]
    k = n*n
    for i, u in enumerate(literals):
        for j, v in enumerate(literals):
            if abs(u) != abs(v):
                pay[i][j] = (8*k, 4*k)
            elif u == v:
                pay[i][j] = (2*k, 10*k)
        for j, clause in enumerate(formula, 2*n):
            if u not in clause:
                pay[i][j] = (0, 4*k + 7*n)
        pay[i][-2] = (0, 4*k + 6*n - 1)
    for j in range(2*n, size - 1):
        pay[-1][j] = (2, 0)
    pay[-1][-1] = (1, 1)
    return pay


def best_responses(pay, x, y):
    """Compare every pure deviation with the actual expected payoff."""
    for strategy in (x, y):
        assert min(strategy) >= 0 and sum(strategy) == 1
    row = [sum(b * pair[0] for b, pair in zip(y, line)) for line in pay]
    col = [sum(a * pair[1] for a, pair in zip(x, line)) for line in zip(*pay)]
    u = sum(a * v for a, v in zip(x, row))
    v = sum(b * w for b, w in zip(y, col))
    return max(row) <= u and max(col) <= v, (u, v)


def check(n, formula, totals):
    totals["formulas"] += 1
    even, odd = (parity_counts(n, formula, b) for b in (False, True))
    pay = game(n, formula) if n >= 3 and formula and all(formula) else None
    if pay:
        anchor = [0] * (len(pay)-1) + [1]
        assert best_responses(pay, anchor, anchor) == (True, (1, 1))
        assert all(line[-1][0] < 1 for line in pay[:-1])
        assert all(pair[1] < 1 for pair in pay[-1][:-1])
        totals["strict anchors"] += 1
    direct = 0
    for z in product((0, 1), repeat=n):
        chosen = {i if bit else -i for i, bit in enumerate(z, 1)}
        failures = sum(chosen.isdisjoint(c) for c in formula)
        sat = failures == 0
        direct += sat
        assert even[z] + odd[z] == 2**failures, (n, formula, z)
        assert even[z] - odd[z] == sat, (n, formula, z)
        totals["assignments"] += 1
        if not pay:
            continue
        a, b = 8*n*n - 6*n, 4*n*n + 6*n
        for sigma, tau in ((Fraction(1), Fraction(1)),
                           (Fraction(1, 1+b), Fraction(1, 1+a))):
            x, y = [0] * len(pay), [0] * len(pay)
            x[-1], y[-1] = 1-sigma, 1-tau
            for i, bit in enumerate(z):
                x[2*i + bit], y[2*i + bit] = sigma/n, tau/n
            equilibrium, utilities = best_responses(pay, x, y)
            assert utilities == (a*tau, b*sigma)
            assert equilibrium == sat, (n, formula, z, sigma, tau)
            totals["non-anchor profiles"] += 1
            totals["non-anchor equilibria found"] += equilibrium
    assert sum(even.values()) - sum(odd.values()) == direct
    totals["direct solutions"] += direct
    totals["even extensions"] += sum(even.values())
    totals["odd extensions"] += sum(odd.values())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions are required. Run without -O.")
    totals = Counter()
    for n, formula in instances():
        check(n, formula, totals)
    for key, count in totals.items():
        print(f"{key} = {count}")

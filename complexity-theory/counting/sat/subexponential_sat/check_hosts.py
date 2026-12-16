#!/usr/bin/env python3
"""Small exact checks for the host reduction. Python 3.10+, no packages.

Run 'python3 check_hosts.py' with assertions enabled. Signed literals use
indices 1,...,n. For example, (1, -3) means x_1 OR (NOT x_3). An owner
tuple assigns each variable to a zero-based block. The first literal of
each normalized clause identifies its host.

This is a tiny-instance reference, not the asymptotically fast contractor.
It computes contractions by enumerating the compressed edge strings. Every
candidate loss is checked against an independent full-assignment count.
The greedy rule and the recursion use only the contraction's residue.
"""
if not __debug__:
    raise RuntimeError("Run the finite checks with assertions enabled.")

from itertools import combinations, product
from random import Random
from collections import Counter


def subsets(mask):
    """All submasks, including zero, using global variable positions."""
    s = mask
    while True:
        yield s
        if not s:
            break
        s = (s - 1) & mask


def bits(mask):
    return [1 << j for j in range(mask.bit_length()) if mask >> j & 1]


def normalize(clauses, n):
    out = []
    for raw in clauses:
        c = tuple(dict.fromkeys(raw))
        if any(not 1 <= abs(lit) <= n for lit in c):
            raise ValueError("literal outside declared range")
        if not any(-lit in c for lit in c):
            out.append(c)
    return out


def brute_count(owners, clauses):
    """Independent ordinary Boolean evaluator on the original formula."""
    def true_on(lit, x):
        return bool(x >> (abs(lit) - 1) & 1) == (lit > 0)
    return sum(all(any(true_on(lit, x) for lit in c) for c in clauses)
               for x in range(1 << len(owners)))


class Model:
    def __init__(self, owners, clauses, stats):
        self.n = len(owners)
        self.k = max(map(len, clauses))
        self.groups = range(1 + max(owners))
        self.own = [sum(1 << j for j, g in enumerate(owners) if g == h)
                    for h in self.groups]
        self.tests = [[] for _ in self.groups]
        self.remote = [0] * len(self.groups)
        self.stats = stats
        for clause in clauses:
            g = owners[abs(clause[0]) - 1]
            pos = sum(1 << (lit - 1) for lit in clause if lit > 0)
            neg = sum(1 << (-lit - 1) for lit in clause if lit < 0)
            self.tests[g].append((pos, neg))
            self.remote[g] |= (pos | neg) & ~self.own[g]

        # Complete truth tables are used only for these small tests.
        self.cube = range(1 << self.n)
        self.words = [
            [sum(1 << j for j, (pos, neg) in enumerate(host)
                 if (x & pos) == 0 and (x & neg) == neg)
             for x in self.cube] for host in self.tests]

    def passes(self, g, rows, x):
        # Each row masks a subset of clauses. All rows except the last
        # must have parity zero. The last must have parity one.
        w = self.words[g][x]
        return all(((row & w).bit_count() & 1) == (j == len(rows) - 1)
                   for j, row in enumerate(rows))

    def truth_mass(self, history):
        # Diagnostic only. This number is never used to select a row.
        return sum(all(self.passes(g, history[g], x) for g in self.groups)
                   for x in self.cube)

    def contract(self, history, p):
        """Loopless sum of the host tensors modulo 2^p.

        For each ordered pair g != h, S_gh is a subset of the variables
        at h read by g. The wire strings rank these sets at fixed sizes.
        If two hosts request the same variable, its one value is enforced
        only once in the union of incoming requests.
        """
        stats = self.stats
        stats["candidate queries"] += 1
        modulus = 1 << p
        r = sum(map(len, history))
        active = sum(bool(rowlist) for rowlist in history)
        assert p >= 1 and r + p - 1 <= self.n + active
        stats["minimum precision"] = min(stats.get("minimum precision", p), p)
        stats["maximum precision"] = max(stats["maximum precision"], p)
        cap = (self.k - 1) * (r + p - 1)
        local = []
        for g in self.groups:
            rows = history[g]
            table = {}
            for xg in subsets(self.own[g]):
                for s in subsets(self.remote[g]):
                    # Coefficient of the external squarefree monomial s
                    # after fixing the local assignment xg.
                    a = sum((-1) ** (s.bit_count() - t.bit_count())
                            * self.passes(g, rows, xg | t)
                            for t in subsets(s))
                    if s:
                        assert self.k > 1
                        q = (s.bit_count() + self.k - 2) // (self.k - 1)
                        assert a % (1 << max(0, q - len(rows))) == 0
                    table[xg, s] = a % modulus
            local.append(table)

        # Each pair's list is in lexicographic order of bit positions.
        pairs = [(g, h, bits(self.remote[g] & self.own[h]))
                 for g in self.groups for h in self.groups
                 if self.remote[g] & self.own[h]]
        assert all(g != h for g, h, _ in pairs)
        value = 0
        for sizes in product(*(range(len(pool) + 1) for _, _, pool in pairs)):
            if sum(sizes) > cap:
                stats["pruned size arrays"] += 1
                continue
            lists = [[sum(c) for c in combinations(pool, size)]
                     for (_, _, pool), size in zip(pairs, sizes)]
            domains = [range(1 << (len(lst) - 1).bit_length()) for lst in lists]
            for indices in product(*domains):
                if any(j >= len(lst) for j, lst in zip(indices, lists)):
                    stats["unused index strings"] += 1
                    continue
                stats["valid index tuples"] += 1
                out = [0] * len(self.groups)
                inc = [0] * len(self.groups)
                for (g, h, _), lst, j in zip(pairs, lists, indices):
                    s = lst[j]
                    out[g] |= s
                    inc[h] |= s
                term = 1
                for h in self.groups:
                    # The host sums its own bits, subject to x_h >= inc[h].
                    tensor = sum(local[h][inc[h] | free, out[h]]
                                 for free in subsets(self.own[h] ^ inc[h]))
                    term = term * tensor % modulus
                value = (value + term) % modulus
        assert value == self.truth_mass(history)
        return value

    def intersection(self, hosts, history, mass):
        """Count prefixes with a violation at each still requested host."""
        if not hosts or not mass:
            return mass
        g, *tail = hosts
        assert not history[g]
        subtotal = 0
        for t in range(1, mass.bit_length() + 1):
            p = mass.bit_length() - t + 1
            best = -1
            winner = None
            for row in range(1 << len(self.tests[g])):
                trial = history.copy()
                trial[g] = history[g] + (row,)
                loss = self.contract(trial, p)
                if loss > best:
                    best, winner = loss, trial
            # Only tests of the proof invariant use the true remaining mass.
            residual = sum(
                all(self.passes(h, history[h], x) for h in self.groups if h != g)
                and self.words[g][x] != 0
                and all((a & self.words[g][x]).bit_count() % 2 == 0
                        for a in history[g])
                for x in self.cube)
            assert residual <= mass >> (t - 1)
            assert best <= residual <= 2 * best
            if not best:
                break
            subtotal += self.intersection(tail, winner, best)
            # For the next trial, the previous rejecting row must now pass.
            history = winner
        else:
            assert residual == best
        return subtotal

    def count(self):
        total = 0
        for which in subsets((1 << len(self.groups)) - 1):
            chosen = [g for g in self.groups if which >> g & 1]
            term = self.intersection(chosen, [()] * len(self.groups), 1 << self.n)
            assert term == sum(all(self.words[g][x] for g in chosen)
                               for x in self.cube)
            total += (-1) ** len(chosen) * term
        return total


def count(owners, formula, stats):
    clauses = normalize(formula, len(owners))
    if not clauses:
        return 1 << len(owners)
    if () in clauses:
        return 0
    return Model(owners, clauses, stats).count()


def examples():
    yield (), []
    yield (), [()]
    yield (0, 1, 1), [(1, -1), (2, 2), (-2,), (-3, 1)]
    yield (0, 0, 0, 0), [(1,), (-2,), (3,), (4,)]
    yield (0, 1, 2, 2), [(1, 2), (2, 3), (3, 1), (-1, 3), (-2, 1)]
    yield (0, 1, 1, 1), [(1, 2), (1, 3), (1, -4), (2, 1)]
    yield (0, 1, 2), [(1, 2), (1, -3), (-2, -1), (2, 3), (-3, 1), (3, -2)]
    yield (0, 1, 2, 2, 1), [(1, 3, 4), (2, -3, -5), (-3, 1, -2), (4, 1, 5)]
    yield (0, 1, 1), [(-1, 2), (-1, 2), (1, 1, 2), (-2, -1), (1, -2)]
    # All subformulas of the four possible binary clauses on two variables.
    base = [(1, 2), (-1, 2), (-2, 1), (-2, -1)]
    for subset in subsets(15):
        yield (0, 1), [c for j, c in enumerate(base) if subset >> j & 1]
    rng = Random(20261214)
    for _ in range(40):
        n = rng.randint(2, 5)
        groups = rng.randint(1, min(3, n))
        owners = tuple(j % groups for j in range(n))
        formula = []
        for _ in range(rng.randint(1, 6)):
            members = rng.sample(range(1, n + 1), rng.randint(1, min(3, n)))
            formula.append(tuple(j * rng.choice((-1, 1)) for j in members))
        yield owners, formula


def main():
    if not __debug__:
        raise SystemExit("Run without -O. These checks use assert.")
    stats = Counter()
    for owners, clauses in examples():
        expected = brute_count(owners, clauses)
        actual = count(owners, clauses, stats)
        assert actual == expected, (owners, clauses, actual, expected)
        stats["formulas"] += 1
    assert stats["pruned size arrays"] > 0 and stats["unused index strings"] > 0
    print("All host checks passed.")
    for key in sorted(stats):
        print(f"{key}: {stats[key]}")


if __name__ == "__main__":
    main()

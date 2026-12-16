#!/usr/bin/env python3
"""Exact finite checks of the weighted residue-tree argument.

These checks exercise the new finite lemma; they do not substitute for its proof.
Only the Python standard library is used.
"""
from fractions import Fraction as Q
from itertools import product
import json
from pathlib import Path


def configs(n, budget):
    """All multiplicity vectors of length n and total at most budget."""
    if n == 0:
        yield ()
        return
    for k in range(budget + 1):
        for tail in configs(n - 1, budget - k):
            yield (k,) + tail


def greedy(p, h, roots, denominators):
    mod = p ** h
    residues = tuple(a for a in range(mod) if a % p)
    eh = len(residues)
    weights = [sum(Q(row[k], 1) / d for row, d in zip(roots, denominators))
               for k in range(eh)]
    mass = sum(weights)
    candidates = tuple(range(eh))
    levels = []
    for j in range(1, h + 1):
        mj = p ** j
        labels = sorted({residues[k] % mj for k in candidates})
        branches = [tuple(k for k in candidates if residues[k] % mj == label)
                    for label in labels]
        candidates = min(branches, key=lambda b: (sum(weights[k] for k in b), b))
        current = sum(weights[k] for k in candidates)
        ej = (p - 1) * p ** (j - 1)
        assert current <= mass / ej
        levels.append(current)
    assert len(candidates) == 1
    k = candidates[0]
    if weights[k] == 0:
        weighted_excess = sum(
            ((p - 1) * p ** (j - 1) * levels[j - 1]
             for j in range(1, h)), Q(0)
        ) / eh
        assert weighted_excess <= (h - 1) * mass / eh
    else:
        weighted_excess = None
    return residues, k, mass / eh, weighted_excess


def excess(p, h, residues, roots, k):
    if roots[k]:
        return None
    eh = len(residues)
    result = Q(0)
    for b, m in zip(residues, roots):
        if not m:
            continue
        diff = abs(residues[k] - b)
        ell = 0
        while diff % p == 0:
            ell += 1
            diff //= p
        result += Q(m * (p ** ell - 1), eh)
    return result


def main():
    counts = {"weighted_instances": 0, "strict_good_certificates": 0,
              "blocked_instances": 0, "integer_capacity_instances": 0}
    for p, h in [(2, 1), (2, 2), (2, 3), (3, 1)]:
        eh = (p - 1) * p ** (h - 1)
        roots_list = list(configs(eh, eh))
        for roots in product(roots_list, repeat=2):
            for savings in product([Q(0), Q(1, 2)], repeat=2):
                for delta in [Q(1, 4), Q(1)]:
                    ds = [s + delta for s in savings]
                    residues, chosen, A, weighted = greedy(p, h, roots, ds)
                    counts["weighted_instances"] += 1
                    bound = Q(1) / max(Q(h - 1), max(ds))
                    losses = []
                    for k in range(eh):
                        es = [excess(p, h, residues, row, k) for row in roots]
                        loss = None if any(e is None for e in es) else sum(
                            max(Q(0), e - s) for e, s in zip(es, savings))
                        losses.append(loss)
                    if A < bound:
                        counts["strict_good_certificates"] += 1
                        assert weighted is not None
                        assert losses[chosen] is not None and losses[chosen] < delta
                    blocked = all(x is None or x > delta for x in losses)
                    if blocked:
                        counts["blocked_instances"] += 1
                        assert A >= bound
    for p, h in [(2, 1), (2, 2), (2, 3), (3, 1), (3, 2)]:
        eh = (p - 1) * p ** (h - 1)
        cap = Q(h - 1) - Q(1, p - 1) + Q(1, eh)
        for row in configs(eh, eh - 1):
            residues, chosen, A, weighted = greedy(p, h, [row], [Q(1)])
            assert weighted is not None
            assert excess(p, h, residues, row, chosen) <= cap
            counts["integer_capacity_instances"] += 1
    result = {"status": "all exact rational checks passed", **counts,
              "coverage": "Two-member weighted cases for (p,h)=(2,1),(2,2),(2,3),(3,1), all root multiplicities up to one full shell per member; integer capacity through (3,2)."}
    Path(__file__).with_name("weighted_greedy_results.json").write_text(
        json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()

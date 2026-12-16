"""Exhaustive finite checks; no fast external solver is implemented here."""

from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement, product
from math import comb
import json

from classical import CNF, ProjectionIndex
from moments import evaluate, histogram_moment, positive_indicator, support_residual


def partial_assignments(bits):
    for states in product((-1, 0, 1), repeat=bits):
        yield {i: state for i, state in enumerate(states) if state != -1}


def verify_histograms():
    checked = 0
    for masses in product(range(3), repeat=4):
        histogram = {i + 1: h for i, h in enumerate(masses) if h}
        oracle = histogram_moment(histogram)
        result = positive_indicator(oracle)
        d = len(histogram)
        assert result.distinct == d
        assert result.count == sum(histogram.values())
        assert tuple(result.queried) == tuple(range(1, 2 * d + 2))
        assert evaluate(result.coefficients, 0) == 0
        assert all(evaluate(result.coefficients, a) == 1 for a in histogram)
        assert support_residual(result.coefficients, oracle) == 0
        bounded = positive_indicator(oracle, d)
        assert bounded.coefficients == result.coefficients
        assert bounded.count == result.count
        assert len(bounded.queried) == (2 * d if d else 1)
        checked += 1
    # The same identity is valid for positive rational atoms and masses.
    rational = {Fraction(1, 7): Fraction(3, 2), Fraction(2, 3): Fraction(5, 4)}
    result = positive_indicator(histogram_moment(rational))
    assert result.distinct == 2 and result.count == Fraction(11, 4)
    assert all(evaluate(result.coefficients, a) == 1 for a in rational)
    assert support_residual(result.coefficients, histogram_moment(rational)) == 0
    return checked + 1


def verify_projection_indices():
    tables = restrictions = ranks = 0
    for bits in range(3):
        for fibres in product(range(4), repeat=1 << bits):
            index = ProjectionIndex(fibres)
            support = [x for x, a in enumerate(fibres) if a]
            assert index.size == len(support)
            for fixed in partial_assignments(bits):
                expected = sum(all(((x >> b) & 1) == v for b, v in fixed.items())
                               for x in support)
                assert index.count(fixed) == expected
                restrictions += 1
            for rank, x in enumerate(support):
                assert index.rank(x) == rank
                assert index.unrank(rank) == x
                ranks += 1
            tables += 1
    return {"fibre_tables": tables, "restricted_counts": restrictions,
            "rank_unrank_pairs": ranks}


def verify_moment_lower_bounds():
    tests = 0
    for d in range(1, 9):
        # Known D: two D-atom histograms agree through moment 2D-1.
        odd = {i: comb(2 * d, i) for i in range(1, 2 * d + 1, 2)}
        even = {i: comb(2 * d, i) for i in range(2, 2 * d + 1, 2)}
        assert len(odd) == len(even) == d
        mo, me = histogram_moment(odd), histogram_moment(even)
        assert all(mo(t) == me(t) for t in range(1, 2 * d))
        assert mo(2 * d) != me(2 * d)
        assert sum(odd.values()) == (1 << (2 * d - 1))
        assert sum(even.values()) == (1 << (2 * d - 1)) - 1
        for histogram in (odd, even):
            result = positive_indicator(histogram_moment(histogram), d)
            assert result.count == sum(histogram.values())
        # Unknown D: D versus D+1 atoms agree through moment 2D.
        odd = {i: comb(2 * d + 1, i) for i in range(1, 2 * d + 2, 2)}
        even = {i: comb(2 * d + 1, i) for i in range(2, 2 * d + 2, 2)}
        assert len(odd) == d + 1 and len(even) == d
        mo, me = histogram_moment(odd), histogram_moment(even)
        assert all(mo(t) == me(t) for t in range(1, 2 * d + 1))
        assert mo(2 * d + 1) != me(2 * d + 1)
        assert sum(odd.values()) - sum(even.values()) == 1
        tests += 2
    return tests


def verify_cnf_replicas():
    cases = [CNF(0, 0, ()), CNF(0, 1, ()), CNF(1, 0, ()),
             CNF(2, 2, ((1, 3), (-1, 4), (-3, -4))),
             CNF(2, 1, ((1, 3), (-1, -3))),
             CNF(1, 2, ((1,), (-1,)))]
    clauses = [(), (1,), (-1,), (2,), (-2,), (3,), (-3,),
               (1, 2), (1, -2), (-1, 2), (-1, -2),
               (2, 3), (2, -3), (-2, 3), (-2, -3),
               (1, -1), (1, 2, 3), (-1, -2, -3)]
    for pair in combinations_with_replacement(clauses, 2):
        cases.append(CNF(1, 2, pair))
    checks = 0
    for cnf in cases:
        fibres = cnf.fibres()
        index = ProjectionIndex(fibres)
        assert index.size == sum(bool(a) for a in fibres)
        for fixed in partial_assignments(cnf.visible_bits):
            for t in range(1, 4):
                replica = cnf.replicate(t, fixed)
                assert replica.visible_bits == cnf.visible_bits
                assert replica.hidden_bits == t * cnf.hidden_bits
                assert replica.count_bruteforce() == index.moment(t, fixed)
                assert len(replica.clauses) == t * len(cnf.clauses) + len(fixed)
                checks += 1
    return {"cnf_instances": len(cases), "replica_equalities": checks}


def main():
    report = {"histograms": verify_histograms(),
              **verify_projection_indices(),
              "moment_lower_bound_pairs": verify_moment_lower_bounds(),
              **verify_cnf_replicas(),
              "arithmetic": "exact integers and fractions",
              "external_fast_solver": "not implemented; reference checks only"}
    print(json.dumps(report, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()

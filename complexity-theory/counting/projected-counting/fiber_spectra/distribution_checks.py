"""Independent small truth-table and exact probability checks for distribution.py.

Exhaustive operations are deliberately confined to this validation file and
the supplied small DPLL counter.  They do not implement the asymptotic solver.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from random import Random

from cnf import CNF, CircuitBuilder, fiber_counts
from distribution import JointCounter
from projected import ProjectedCounter


def relation_from_fibers(values, hidden=2):
    """Build a small truth-table CNF with exactly the requested fibers."""
    n = (len(values) - 1).bit_length()
    assert len(values) == 1 << n
    assert min(values) >= 0 and max(values) <= 1 << hidden
    clauses = []
    for x in product((0, 1), repeat=n):
        index = sum(bit << (n - 1 - i) for i, bit in enumerate(x))
        for y in product((0, 1), repeat=hidden):
            number = sum(bit << (hidden - 1 - i) for i, bit in enumerate(y))
            if number >= values[index]:
                word = x + y
                clauses.append(tuple(-(i + 1) if bit else i + 1 for i, bit in enumerate(word)))
    return CNF(n + hidden, tuple(clauses)), tuple(range(1, n + 1))


def check(left, lv, right, rv, *, coupling=True, existing=False):
    direct_left = fiber_counts(left, lv)
    direct_right = fiber_counts(right, rv)
    if existing:
        joint = JointCounter(ProjectedCounter(left, lv), ProjectedCounter(right, rv))
    else:
        joint = JointCounter(left, right, left_visible=lv, right_visible=rv)
    expected = Counter((direct_left[x], direct_right[x]) for x in direct_left)
    assert all(count == expected[pair] for pair, count in joint.histogram.items())
    assert joint.oracle_calls == joint.left.spectrum.degree * joint.right.spectrum.degree

    for length in range(joint.nvisible + 1):
        for prefix in product((0, 1), repeat=length):
            for a, b in joint.histogram:
                expected_count = sum(
                    x[:length] == prefix and direct_left[x] == a and direct_right[x] == b
                    for x in direct_left
                )
                assert joint.class_count(a, b, prefix) == expected_count
            assert joint.count_classes(joint.histogram, prefix) == 1 << (joint.nvisible - length)
    for a, b in joint.histogram:
        members = sorted(x for x in direct_left if direct_left[x] == a and direct_right[x] == b)
        for rank, word in enumerate(members):
            assert joint.unrank_class(a, b, rank) == word
            assert joint.rank_class(a, b, word) == rank
        if members:
            assert joint.sample_class(a, b, Random(17)) in members

    z_left, z_right = sum(direct_left.values()), sum(direct_right.values())
    if not z_left or not z_right:
        try:
            joint.maximal_coupling()
        except ValueError:
            pass
        else:
            raise AssertionError("An empty law cannot be normalized")
        return joint
    tv = sum(abs(Fraction(direct_left[x], z_left) - Fraction(direct_right[x], z_right))
             for x in direct_left) / 2
    assert joint.total_variation() == tv
    selected = joint.distinguishing_classes()
    event = sorted(x for x in direct_left if direct_left[x] * z_right > direct_right[x] * z_left)
    assert joint.count_classes(selected) == len(event)
    for rank, word in enumerate(event):
        assert joint.unrank_classes(selected, rank) == word
        assert joint.rank_classes(selected, word) == rank

    if coupling:
        d, w, r = joint.coupling_ticket_totals()
        law = defaultdict(Fraction)
        for first in range(d):
            if first < w:
                law[joint.couple_from_tickets(first)] += Fraction(1, d)
            else:
                for second in range(r):
                    law[joint.couple_from_tickets(first, second)] += Fraction(1, d * r)
        assert sum(law.values()) == 1
        for x in direct_left:
            assert sum(prob for (a, b), prob in law.items() if a == x) == Fraction(direct_left[x], z_left)
            assert sum(prob for (a, b), prob in law.items() if b == x) == Fraction(direct_right[x], z_right)
        assert sum(prob for (a, b), prob in law.items() if a == b) == 1 - tv
        pair = joint.maximal_coupling(Random(29))
        assert law[pair] > 0
    return joint


def run():
    examples = [
        ([1, 1, 3, 3], [2, 2, 1, 1]),
        ([0, 1, 2, 3], [3, 2, 1, 0]),
        ([2, 0], [0, 2]),
        ([3, 1], [3, 1]),
        ([0, 0], [1, 2]),
        ([4], [2]),
    ]
    for a, b in examples:
        left, lv = relation_from_fibers(a)
        right, rv = relation_from_fibers(b)
        check(left, lv, right, rv)
    print("Truth-table relations: six joint histograms, all prefixes, class ranks and exact coupling laws")

    left = CircuitBuilder(3)
    left_out = left.and_gate(1, 2)
    right = CircuitBuilder(3)
    right_out = right.xor_gate(1, 2)
    result = check(left.formula(), (left_out,), right.formula(), (right_out,), existing=True)
    assert result.total_variation() == Fraction(1, 4)
    print("Uniform-seed circuits and reused marginal counters: AND versus XOR has TV = 1/4")


if __name__ == "__main__":
    run()

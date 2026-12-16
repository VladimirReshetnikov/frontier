"""Independent small-instance checks for CNF replicas and projected access.

All 256 relations on three Boolean variables are represented by truth-table
CNFs.  Expected fibers come from their truth tables, independently of both
the replica compiler and the ordinary DPLL counter.  Nonstandard visible
orders check that output coordinates are not accidentally sorted.  These
checks exercise the reduction, not the external subexponential algorithm.

Run with assertions enabled: python3 -B cnf_checks.py
"""

from collections import Counter
from dataclasses import dataclass
from itertools import product

from cnf import CNF, CircuitBuilder, compile_replicas, count_models, fiber_counts
from moments import recover_histogram
from projected import ProjectedCounter


@dataclass
class Checks:
    cases: int = 0
    ordinary_queries: int = 0
    prefix_counts: int = 0
    prefix_moments: int = 0
    rank_pairs: int = 0
    invalid_ranks: int = 0
    max_query_variables: int = 0
    functional_inputs: int = 0


def raises_value_error(callback):
    try:
        callback()
    except ValueError:
        return
    raise AssertionError("Expected ValueError")


def truth_table_cnf(nvars, mask):
    """Forbid exactly the assignments whose lexicographic mask bit is zero."""
    words = tuple(product((0, 1), repeat=nvars))
    if not 0 <= mask < 1 << len(words):
        raise ValueError("truth-table mask out of range")
    accepted = {word for i, word in enumerate(words) if mask >> i & 1}
    clauses = tuple(
        tuple(-(i + 1) if bit else i + 1 for i, bit in enumerate(word))
        for word in words if word not in accepted
    )
    formula = CNF(nvars, clauses)
    assert all(formula.accepts(word) == (word in accepted) for word in words)
    return formula, accepted


def all_prefixes(length):
    for size in range(length + 1):
        yield from product((0, 1), repeat=size)


def check_relation(stats, formula, visible, accepted=None):
    visible = tuple(visible)
    hidden_count = formula.nvars - len(visible)
    if accepted is None:
        accepted = {
            word for word in product((0, 1), repeat=formula.nvars)
            if formula.accepts(word)
        }
    expected = {word: 0 for word in product((0, 1), repeat=len(visible))}
    for assignment in accepted:
        expected[tuple(assignment[v - 1] for v in visible)] += 1
    assert fiber_counts(formula, visible) == expected
    image = sorted(word for word, count in expected.items() if count)
    histogram = dict(Counter(expected.values()))
    histogram.setdefault(0, 0)
    positive_levels = sum(a > 0 for a in histogram)

    def ordinary(query):
        stats.ordinary_queries += 1
        stats.max_query_variables = max(stats.max_query_variables, query.nvars)
        return count_models(query)

    counter = ProjectedCounter(formula, visible, counter=ordinary)
    assert counter.spectrum.degree == positive_levels
    assert counter.spectrum.image_size == len(image)
    assert counter.oracle_calls == 2 * positive_levels + 1
    assert recover_histogram(
        counter.spectrum,
        domain_size=1 << len(visible),
        upper_bound=1 << hidden_count,
    ) == dict(sorted(histogram.items()))

    maximum_order = 2 * positive_levels + 1
    unrestricted_queries = {
        order: compile_replicas(formula, visible, order)
        for order in range(1, maximum_order + 1)
    }
    visible_set = set(visible)
    m0 = sum(all(abs(lit) in visible_set for lit in clause)
             for clause in formula.clauses)
    m1 = len(formula.clauses) - m0
    for order, query in unrestricted_queries.items():
        assert query.nvars <= len(visible) + order * hidden_count
        assert len(query.clauses) <= m0 + order * m1

    for prefix in all_prefixes(len(visible)):
        restricted = {word: count for word, count in expected.items()
                      if word[:len(prefix)] == prefix}
        assert counter.count(prefix) == sum(count > 0 for count in restricted.values())
        stats.prefix_counts += 1
        for order in range(1, maximum_order + 1):
            expected_moment = sum(count ** order for count in restricted.values())
            assert counter.moment(order, prefix) == expected_moment
            query = compile_replicas(formula, visible, order, prefix)
            # Prefixes are substituted and simplified, never charged as a
            # growing new block of unit clauses.  This matters when m << n.
            assert len(query.clauses) <= len(unrestricted_queries[order].clauses)
            assert query.nvars <= unrestricted_queries[order].nvars
            assert max(map(len, query.clauses), default=0) <= max(
                map(len, formula.clauses), default=0)
            stats.prefix_moments += 1

    for rank, word in enumerate(image):
        assert counter.unrank(rank) == word
        assert counter.rank(word) == rank
        stats.rank_pairs += 1
    raises_value_error(lambda: counter.unrank(-1))
    raises_value_error(lambda: counter.unrank(len(image)))
    stats.invalid_ranks += 2
    for word, count in expected.items():
        if not count:
            raises_value_error(lambda word=word: counter.rank(word))
            stats.invalid_ranks += 1
    stats.cases += 1


def check_functional(stats, builder, inputs, visible, gate_values):
    """Check each seed's unique full extension before projected counting."""
    formula = builder.formula()
    accepted = set()
    for seed in product((0, 1), repeat=inputs):
        extensions = [seed + tail
                      for tail in product((0, 1), repeat=formula.nvars - inputs)
                      if formula.accepts(seed + tail)]
        expected_extension = seed + tuple(gate_values(seed))
        assert extensions == [expected_extension]
        accepted.add(expected_extension)
        # The model-count normalizer is 2**inputs, not 2**formula.nvars.
        stats.functional_inputs += 1
    assert len(accepted) == 1 << inputs
    assert count_models(formula) == 1 << inputs
    stats.ordinary_queries += 1
    check_relation(stats, formula, visible, accepted)


def run():
    stats = Checks()
    for mask in range(256):
        formula, accepted = truth_table_cnf(3, mask)
        for visible in ((3, 1), (1, 3)):
            check_relation(stats, formula, visible, accepted)
    truth_queries = stats.ordinary_queries
    print("Exhaustive three-variable relations: 256 truth tables, "
          f"512 visible-order cases, {truth_queries} ordinary DPLL calls")

    # A zero-bit visible word is a genuine output value, not an empty domain.
    for mask in range(2):
        formula, accepted = truth_table_cnf(0, mask)
        check_relation(stats, formula, (), accepted)
    for mask in range(4):
        formula, accepted = truth_table_cnf(1, mask)
        for visible in ((), (1,)):
            check_relation(stats, formula, visible, accepted)
    for mask in (0, 1, 0x55, 0x80, 0xFF):
        formula, accepted = truth_table_cnf(3, mask)
        for visible in ((), (3, 1, 2)):
            check_relation(stats, formula, visible, accepted)

    # Declared variables absent from the clauses exercise both types of free
    # variable; tautologies and repetitions also test resource accounting.
    special = (
        CNF(4, ()),
        CNF(4, ((),)),
        CNF(4, ((4,),)),
        CNF(4, ((1,),)),
        CNF(4, ((4, 1), (-4, 1))),
        CNF(4, ((1, -1), (4,), (4,), (2, -2))),
    )
    for formula in special:
        for visible in ((4, 2), (2, 4)):
            check_relation(stats, formula, visible)

    for mask in (0, 0xFFFF, 0x1234, 0x8421, 0x33FF, 0x9696, 0xEEEE, 0x00FF):
        formula, accepted = truth_table_cnf(4, mask)
        check_relation(stats, formula, (4, 2), accepted)

    gates = CircuitBuilder(2)
    conjunction = gates.and_gate(1, 2)
    parity = gates.xor_gate(1, 2)
    complement = gates.not_gate(conjunction)
    check_functional(stats, gates, 2, (parity, conjunction, complement),
                     lambda s: (s[0] & s[1], s[0] ^ s[1], 1 - (s[0] & s[1])))

    gates = CircuitBuilder(1)
    inverse = gates.not_gate(1)
    restored = gates.not_gate(inverse)
    check_functional(stats, gates, 1, (restored, 1),
                     lambda s: (1 - s[0], s[0]))

    gates = CircuitBuilder(3)
    conjunction = gates.and_gate(1, 2)
    check_functional(stats, gates, 3, (conjunction,),
                     lambda s: (s[0] & s[1],))

    print("Empty/free-variable, four-variable and functional-circuit cases: "
          f"{stats.cases - 512}; {stats.functional_inputs} uniquely extended circuit seeds")
    print(f"Totals: {stats.cases} cases; {stats.ordinary_queries} ordinary DPLL calls; "
          f"{stats.prefix_counts} exact prefix counts; {stats.prefix_moments} prefix moments")
    print(f"All rank/unrank pairs: {stats.rank_pairs}; invalid ranks/outputs rejected: "
          f"{stats.invalid_ranks}; maximum compiled variable count: {stats.max_query_variables}")
    print("Every compiled visible prefix preserves the unprefixed clause bound and width.")


if __name__ == "__main__":
    run()

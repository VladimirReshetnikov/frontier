"""Independent exact tests for the reduction, not for a real-feasibility solver.

All arithmetic oracles here use Fraction and a separate scalar/vector
Hamilton-product implementation. In particular, compiler polynomials are
compared with crossing-by-crossing conjugation, not with copied block products.
"""
from __future__ import annotations

import itertools
import json
import unittest
from fractions import Fraction as Q

from block_compiler import (
    Poly, block_count, choose_block_length, compile_bridge_data, qconj, qmul,
)


ONE = (Q(1), Q(0), Q(0), Q(0))
A = (Q(-1, 2), Q(-1, 2), Q(-1, 2), Q(-1, 2))
B = (Q(-1, 2), Q(-1, 2), Q(1, 2), Q(1, 2))
I = (Q(0), Q(1), Q(0), Q(0))
J = (Q(0), Q(0), Q(1), Q(0))
R = (Q(3, 5), Q(4, 5), Q(0), Q(0))
S = (Q(0), Q(0), Q(3, 5), Q(4, 5))


def numeric_product(p, q):
    """Hamilton product through dot and cross products, independently of qmul."""
    scalar_p, scalar_q = p[0], q[0]
    u, v = p[1:], q[1:]
    dot = sum(x * y for x, y in zip(u, v))
    cross = (
        u[1] * v[2] - u[2] * v[1],
        u[2] * v[0] - u[0] * v[2],
        u[0] * v[1] - u[1] * v[0],
    )
    return (scalar_p * scalar_q - dot,) + tuple(
        scalar_p * y + scalar_q * x + z
        for x, y, z in zip(u, v, cross)
    )


def numeric_conjugate(p):
    return (p[0],) + tuple(-x for x in p[1:])


def norm_squared(p):
    return sum(x * x for x in p)


def crossing_step(value, overpass, sign):
    # Unit input is the intended representation domain. Both signs matter here:
    # A and B have nonzero scalar coordinates, so inverse conjugations differ.
    if norm_squared(overpass) != 1:
        raise AssertionError("test oracle requires a unit conjugator")
    left = overpass if sign == 1 else numeric_conjugate(overpass)
    right = numeric_conjugate(left)
    return numeric_product(numeric_product(left, value), right)


def flatten(quaternions):
    return tuple(x for quaternion in quaternions for x in quaternion)


def propagation_assignment(data, block_length, seeds):
    """Fill interior cut positions from literal individual crossing relations."""
    values = list(seeds)
    ends = []
    for index, word in enumerate(data["underpasses"]):
        value = seeds[index]
        for position, (over, sign) in enumerate(word, start=1):
            value = crossing_step(value, seeds[over], sign)
            if position < len(word) and position % block_length == 0:
                values.append(value)
        ends.append(value)
    return values, ends


def expected_sum_of_squares(data, block_length, values):
    """Evaluate F by norm errors and direct conjugation endpoint errors.

    Unit conjugators preserve Euclidean norm. Hence the squared residual
    ||q_end W - W q_start||^2 equals
    ||q_end - W q_start W^{-1}||^2. The latter is evaluated here by the
    original crossings, without building W or reading Formula.blocks.
    """
    seeds = values[:data["b"]]
    if any(norm_squared(seed) != 1 for seed in seeds):
        raise AssertionError("unit seed values required by this independent oracle")
    result = sum((norm_squared(value) - 1) ** 2 for value in values)
    cursor = data["b"]
    for index, word in enumerate(data["underpasses"]):
        actual_start = seeds[index]
        expected_end = actual_start
        for position, (over, sign) in enumerate(word, start=1):
            expected_end = crossing_step(expected_end, seeds[over], sign)
            if position == len(word):
                actual_end = seeds[(index + 1) % data["b"]]
            elif position % block_length == 0:
                actual_end = values[cursor]
                cursor += 1
            else:
                continue
            result += sum((x - y) ** 2 for x, y in zip(actual_end, expected_end))
            actual_start = actual_end
            expected_end = actual_start
    if cursor != len(values):
        raise AssertionError("assignment has unused checkpoint values")
    return result


def all_compositions(total):
    """Enumerate all cuts in a row of total unit positions; no ceiling formula."""
    if total < 1:
        raise ValueError("nonempty chain required")
    for cut_mask in range(1 << (total - 1)):
        parts = []
        current = 1
        for gap in range(total - 1):
            if cut_mask & (1 << gap):
                parts.append(current)
                current = 1
            else:
                current += 1
        yield tuple(parts + [current])


class ExactQuaternionAndPolynomialTests(unittest.TestCase):
    def test_numeric_hamilton_product_and_inverse(self):
        samples = (ONE, A, B, I, J, R, S)
        for p, q in itertools.product(samples, repeat=2):
            with self.subTest(p=p, q=q):
                self.assertEqual(qmul(p, q), numeric_product(p, q))
                self.assertEqual(norm_squared(numeric_product(p, q)),
                                 norm_squared(p) * norm_squared(q))
        for p in samples:
            self.assertEqual(qconj(p), numeric_conjugate(p))
            self.assertEqual(qmul(p, qconj(p)), ONE)
        self.assertNotEqual(numeric_product(A, B), numeric_product(B, A))
        self.assertEqual(numeric_product(numeric_product(A, B), A),
                         numeric_product(numeric_product(B, A), B))

    def test_symbolic_product_against_independent_rational_arithmetic(self):
        p = tuple(Poly.variable(8, index) for index in range(4))
        q = tuple(Poly.variable(8, index) for index in range(4, 8))
        product = qmul(p, q)
        inverse_product = qmul(p, qconj(q))
        samples = (A, B, I, R, S, (Q(2), Q(-1, 3), Q(4, 7), Q(0)))
        for a, b in itertools.product(samples, repeat=2):
            values = a + b
            self.assertEqual(tuple(x.evaluate(values) for x in product),
                             numeric_product(a, b))
            self.assertEqual(tuple(x.evaluate(values) for x in inverse_product),
                             numeric_product(a, numeric_conjugate(b)))

    def test_polynomial_cancellation_and_exact_evaluation(self):
        x, y = Poly.variable(2, 0), Poly.variable(2, 1)
        one = Poly.constant(2, 1)
        expression = (x + y) * (x - y) - x * x + y * y
        self.assertEqual(expression.terms, {})
        expression = (x + one) * (y - one) + x * y
        for a, b in ((Q(2, 3), Q(-4, 5)), (Q(-7), Q(0)), (Q(0), Q(3))):
            self.assertEqual(expression.evaluate((a, b)), (a + 1) * (b - 1) + a * b)
        with self.assertRaises(ValueError):
            expression.evaluate((Q(0),))
        with self.assertRaises(ValueError):
            x + Poly.constant(3, 1)
        with self.assertRaises(ValueError):
            x * Poly.constant(3, 1)


class FormulaReductionTests(unittest.TestCase):
    # The first presentation admits the exact rational braid-relation pair A,B.
    # Its conjugators include repeated seeds and both signs. It is used only as
    # an algebraic fixture; no arbitrary presentation is promoted to a knot.
    REPEATED = {
        "n": 6, "b": 2,
        "underpasses": [
            [(0, -1), (1, 1), (0, 1)],
            [(0, -1), (1, -1), (0, 1)],
        ],
    }
    THREE_SEEDS = {
        "n": 6, "b": 3,
        "underpasses": [
            [(1, 1), (2, -1)],
            [(0, -1), (2, 1), (0, 1)],
            [(2, 1)],
        ],
    }
    ONE_SEED = {
        "n": 4, "b": 1,
        "underpasses": [[(0, 1), (0, -1), (0, 1), (0, 1)]],
    }

    @classmethod
    def setUpClass(cls):
        cls.compiled = {}
        for name, data in (("repeated", cls.REPEATED),
                           ("three", cls.THREE_SEEDS),
                           ("one", cls.ONE_SEED)):
            for cap in range(1, max(map(len, data["underpasses"])) + 1):
                cls.compiled[name, cap] = compile_bridge_data(data, cap)

    def test_satisfying_noncommuting_rational_pair_for_every_cap(self):
        for cap in range(1, 4):
            with self.subTest(cap=cap):
                formula = self.compiled["repeated", cap]
                values, ends = propagation_assignment(self.REPEATED, cap, (A, B))
                self.assertEqual(ends, [B, A])
                self.assertEqual(len(values), formula.quaternion_count)
                self.assertTrue(all(norm_squared(value) == 1 for value in values))
                self.assertEqual(expected_sum_of_squares(self.REPEATED, cap, values), 0)
                self.assertEqual(formula.F.evaluate(flatten(values)), 0)
                self.assertEqual(formula.G.evaluate(flatten(values)), 2)

    def test_formula_against_literal_crossings_for_every_cap(self):
        fixtures = (("repeated", self.REPEATED, (R, S)),
                    ("three", self.THREE_SEEDS, (A, R, S)),
                    ("one", self.ONE_SEED, (B,)))
        auxiliary_samples = (ONE, J, R, (Q(2), Q(1, 3), Q(0), Q(-1, 5)))
        for name, data, seeds in fixtures:
            for cap in range(1, max(map(len, data["underpasses"])) + 1):
                with self.subTest(fixture=name, cap=cap):
                    formula = self.compiled[name, cap]
                    propagated, _ = propagation_assignment(data, cap, seeds)
                    expected = expected_sum_of_squares(data, cap, propagated)
                    self.assertEqual(formula.F.evaluate(flatten(propagated)), expected)
                    self.assertGreaterEqual(expected, 0)
                    arbitrary = list(seeds) + [
                        auxiliary_samples[index % len(auxiliary_samples)]
                        for index in range(formula.quaternion_count - len(seeds))
                    ]
                    expected = expected_sum_of_squares(data, cap, arbitrary)
                    self.assertEqual(formula.F.evaluate(flatten(arbitrary)), expected)
                    self.assertGreaterEqual(expected, 0)
                    self.assertLessEqual(formula.F.degree, 2 * cap + 2)
                    self.assertLessEqual(formula.G.degree, 2)
                    self.assertEqual(formula.F.variables, 4 * formula.quaternion_count)

    def test_norm_and_endpoint_errors_are_both_detected(self):
        for cap in range(1, 3):
            formula = self.compiled["repeated", cap]
            values, _ = propagation_assignment(self.REPEATED, cap, (A, B))
            # A different unit checkpoint violates only endpoint relations.
            changed = list(values)
            changed[2] = ONE
            self.assertTrue(all(norm_squared(value) == 1 for value in changed))
            self.assertGreater(formula.F.evaluate(flatten(changed)), 0)
            self.assertEqual(formula.F.evaluate(flatten(changed)),
                             expected_sum_of_squares(self.REPEATED, cap, changed))
            # A nonunit checkpoint must also be rejected, whatever other terms do.
            changed[2] = (Q(2), Q(0), Q(0), Q(0))
            self.assertGreaterEqual(formula.F.evaluate(flatten(changed)), 9)
            self.assertEqual(formula.F.evaluate(flatten(changed)),
                             expected_sum_of_squares(self.REPEATED, cap, changed))

    def test_seed_distinction_and_auxiliary_independence(self):
        formula = self.compiled["repeated", 1]
        values, _ = propagation_assignment(self.REPEATED, 1, (A, B))
        original_g = formula.G.evaluate(flatten(values))
        for index in range(2, len(values)):
            values[index] = (Q(7), Q(-3), Q(2, 5), Q(0))
        self.assertEqual(formula.G.evaluate(flatten(values)), original_g)
        equal_values, equal_ends = propagation_assignment(self.REPEATED, 1, (A, A))
        self.assertEqual(equal_ends, [A, A])
        self.assertEqual(formula.F.evaluate(flatten(equal_values)), 0)
        self.assertEqual(formula.G.evaluate(flatten(equal_values)), 0)

    def test_distinct_commuting_seeds_fail_relations(self):
        # G alone is a distinction test, not a commutator test. F is essential:
        # its cyclic conjugacy relations force commuting seed values to coincide.
        negative_i = tuple(-x for x in I)
        self.assertEqual(numeric_product(I, negative_i),
                         numeric_product(negative_i, I))
        for cap in range(1, 4):
            formula = self.compiled["repeated", cap]
            values, _ = propagation_assignment(self.REPEATED, cap, (I, negative_i))
            self.assertGreater(formula.G.evaluate(flatten(values)), 0)
            self.assertGreater(formula.F.evaluate(flatten(values)), 0)

    def test_zero_and_one_seed_queries_cannot_claim_nonabelian_image(self):
        empty = compile_bridge_data({"n": 0, "b": 0, "underpasses": []})
        self.assertEqual(empty.F.evaluate(()), 0)
        self.assertEqual(empty.G.evaluate(()), 0)
        self.assertEqual(empty.quaternion_count, 0)
        for cap in range(1, 5):
            formula = self.compiled["one", cap]
            values, ends = propagation_assignment(self.ONE_SEED, cap, (A,))
            self.assertEqual(ends, [A])
            self.assertEqual(formula.F.evaluate(flatten(values)), 0)
            self.assertEqual(formula.G.terms, {})

    def test_export_is_a_formula_and_records_no_solver_execution(self):
        formula = self.compiled["repeated", 2]
        exported = json.loads(json.dumps(formula.to_json()))
        self.assertFalse(exported["metadata"]["solver_executed"])
        self.assertEqual(exported["metadata"]["query"],
                         "exists real variables: F = 0 and G > 0")
        for key in ("F", "G"):
            for coefficient, monomial in exported[key]:
                self.assertIs(type(coefficient), int)
                self.assertEqual(len(monomial), formula.F.variables)
                self.assertTrue(all(type(exponent) is int and exponent >= 0
                                    for exponent in monomial))
        wolfram = formula.wolfram()
        self.assertIn("Resolve[Exists[", wolfram)
        self.assertIn("f == 0 && g > 0", wolfram)
        self.assertIn("UNKNOWN: exact real feasibility did not finish", wolfram)
        self.assertIn("does not establish", wolfram)

    def test_inconsistent_bridge_data_is_rejected(self):
        bad_data = (
            {"n": 0, "b": 1, "underpasses": []},
            {"n": 1, "b": 1, "underpasses": [[]]},
            {"n": 2, "b": 1, "underpasses": [[(0, 1)]]},
            {"n": 1, "b": 1, "underpasses": [[(1, 1)]]},
            {"n": 1, "b": 1, "underpasses": [[(0, 0)]]},
        )
        for data in bad_data:
            with self.subTest(data=data), self.assertRaises(ValueError):
                compile_bridge_data(data)
        with self.assertRaises(ValueError):
            compile_bridge_data(self.REPEATED, 0)


class ExhaustivePartitionOptimizerTests(unittest.TestCase):
    def test_optimizer_against_every_small_chain_partition(self):
        # Enumerate ALL underpass length tuples of total size <=7 and ALL
        # independently chosen internal cuts, rather than reusing the cap rule.
        inspected_partitions = 0
        for total in range(1, 8):
            for lengths in all_compositions(total):
                possibilities = []
                for partition in itertools.product(*(all_compositions(x) for x in lengths)):
                    retained = sum(len(parts) for parts in partition)
                    maximum = max(itertools.chain.from_iterable(partition))
                    proxy = (2 * maximum + 2) ** retained
                    possibilities.append((proxy, maximum, retained))
                    inspected_partitions += 1
                brute_best = min(possibilities)
                chosen = choose_block_length(lengths)
                self.assertEqual((chosen["proxy_integer"], chosen["lambda"], chosen["r"]),
                                 brute_best, msg=f"lengths={lengths}")
                # Independently check the fixed-cap variable-count claim too.
                for cap in range(1, max(lengths) + 1):
                    true_minimum = min(r for _, maximum, r in possibilities if maximum <= cap)
                    self.assertEqual(block_count(lengths, cap), true_minimum)
        self.assertEqual(inspected_partitions, sum(3 ** (n - 1) for n in range(1, 8)))

    def test_optimizer_empty_and_invalid_lengths(self):
        self.assertEqual(choose_block_length([]), {"lambda": 1, "r": 0, "proxy_integer": 1})
        for lengths in ([0], [-1], [True], [1.5], [2, 0]):
            with self.subTest(lengths=lengths), self.assertRaises(ValueError):
                choose_block_length(lengths)


if __name__ == "__main__":
    unittest.main()

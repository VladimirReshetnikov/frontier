"""Independent exact checks for the arithmetic examples and quotient logic.

Only the standard library is needed.  Small integer domains are enumerated to
provide ground truth.  The large-thickness cases aggregate each of 43 base
points with its exact thickness; they never enumerate the third coordinate.

These checks validate the stated reductions and reference implementation.
They do not implement Frank--Tardos compression, the fast tensor-contraction
algorithm, or the published linear-edge multiplication network.
"""

from collections import Counter
from fractions import Fraction
from itertools import product

from moments import (
    count_filtered,
    evaluate,
    projector_coefficients,
    reconstruct,
    recover_histogram,
)


def sign(value):
    return (value > 0) - (value < 0)


def determinant(matrix):
    """Small exact determinant, independently computed by fraction elimination."""
    rows = [list(map(Fraction, row)) for row in matrix]
    result = Fraction(1)
    for col in range(len(rows)):
        pivot = next((row for row in range(col, len(rows)) if rows[row][col]), None)
        if pivot is None:
            return Fraction(0)
        if pivot != col:
            rows[col], rows[pivot] = rows[pivot], rows[col]
            result = -result
        entry = rows[col][col]
        result *= entry
        for row in range(col + 1, len(rows)):
            multiple = rows[row][col] / entry
            for j in range(col + 1, len(rows)):
                rows[row][j] -= multiple * rows[col][j]
            rows[row][col] = Fraction(0)
    return result


def polynomial_from_roots(roots):
    """Multiply linear factors without using the reconstruction implementation."""
    coefficients = [1]
    for root in roots:
        expanded = [0] * (len(coefficients) + 1)
        for index, coefficient in enumerate(coefficients):
            expanded[index] -= root * coefficient
            expanded[index + 1] += coefficient
        coefficients = expanded
    return tuple(map(Fraction, coefficients))


def check_reconstruction(fiber_counts):
    """The tested code receives a moment callback, not the ground-truth fibers."""
    expected = dict(sorted(Counter(fiber_counts.values()).items()))
    calls = []

    def moment(order):
        calls.append(order)
        return sum(cardinality ** order for cardinality in fiber_counts.values())

    spectrum = reconstruct(moment)
    assert spectrum.degree == len(expected)
    assert spectrum.image_size == len(fiber_counts)
    assert spectrum.residual == 0
    assert calls == list(range(1, 2 * len(expected) + 2)) if expected else calls == [1]
    assert spectrum.annihilator == polynomial_from_roots(expected)
    recovered = recover_histogram(spectrum, upper_bound=max(expected, default=1))
    assert recovered == expected
    indicator = projector_coefficients(spectrum)
    assert evaluate(indicator, 0) == 0
    assert all(evaluate(indicator, size) == 1 for size in expected)
    return spectrum


def base_map(point):
    x, y = point
    return x ** 3 - 7 * x + y, y ** 2


def check_cubic_example():
    domain = [(x, y) for x in range(-4, 5) for y in range(-3, 4)
              if x + 2 * y >= -2]
    fibers = Counter(base_map(point) for point in domain)
    assert len(domain) == 43
    assert len(fibers) == 27
    assert Counter(fibers.values()) == {1: 18, 2: 2, 3: 7}
    moments = [sum(size ** order for size in fibers.values()) for order in range(1, 8)]
    assert moments == [43, 89, 223, 617, 1783, 5249, 15583]

    # Check the replica identity against direct ordered tuples, including repeats.
    labels = [base_map(point) for point in domain]
    for order in range(1, 4):
        direct_count = sum(all(label == replica[0] for label in replica[1:])
                           for replica in product(labels, repeat=order))
        assert direct_count == moments[order - 1]

    determinants = [determinant([[moments[i + j] for j in range(size)]
                                 for i in range(size)]) for size in range(1, 5)]
    assert determinants == [43, 1668, 6048, 0]
    spectrum = check_reconstruction(fibers)
    assert spectrum.annihilator == tuple(map(Fraction, [-6, 11, -6, 1]))
    assert projector_coefficients(spectrum) == (0, Fraction(11, 6), -1, Fraction(1, 6))
    assert (moments[2] - 6 * moments[1] + 11 * moments[0]) // 6 == 27
    print("Cubic example: 43 witnesses, 27 outputs, spectrum {1:18, 2:2, 3:7}")
    print("Ordered-tuple moments through order 3 and Hankel determinants 43,1668,6048,0: exact")
    return domain


def check_thickened_examples(domain):
    for thickness in (1, 2, 5, 2 ** 100):
        other = 2 * thickness + 3
        fibers = Counter()
        for point in domain:
            fibers[base_map(point)] += thickness if point[0] < 0 else other
        expected = {
            thickness: 3,
            other: 15,
            2 * thickness + other: 4,
            2 * other: 2,
            thickness + 2 * other: 3,
        }
        assert len(expected) == 5
        assert Counter(fibers.values()) == expected
        assert sum(fibers.values()) == 72 * thickness + 87
        assert len(fibers) == 27
        assert max(fibers.values()) == 5 * thickness + 6
        spectrum = check_reconstruction(fibers)
        assert spectrum.degree == 5
        assert len(spectrum.positive_moments) == 11
    print("Thickened examples: R=1,2,5,2^100; K=2R+3; all five levels and frequencies reconstructed")
    print("Large third-coordinate intervals were aggregated, never enumerated")


def check_visible_and_hidden_filters():
    # Whole-fiber filters reuse the indicator correctly.
    fibers = {"a": 2, "b": 2}
    spectrum = reconstruct(lambda j: sum(size ** j for size in fibers.values()))
    assert count_filtered(spectrum, lambda j: 2 ** j) == 1
    assert count_filtered(spectrum, lambda j: 0) == 0

    # The one-visible-value example in the paper has P(z)=z/2.
    one_fiber = reconstruct(lambda j: 2 ** j)
    indicator = projector_coefficients(one_fiber)
    assert evaluate(indicator, 1) == Fraction(1, 2)
    try:
        count_filtered(one_fiber, lambda j: 1)
    except ValueError:
        pass
    else:
        raise AssertionError("A nonintegral hidden-restriction result was not rejected")

    # More subtly, changing BOTH fibers from size 2 to size 1 gives the wrong
    # integer 1 instead of 2.  Integrality cannot enforce the filter's contract.
    changed_counts = {"a": 1, "b": 1}
    invalid_reuse = count_filtered(spectrum, lambda j: sum(size ** j for size in changed_counts.values()))
    assert invalid_reuse == 1
    assert invalid_reuse != len(changed_counts)
    relearned = reconstruct(lambda j: sum(size ** j for size in changed_counts.values()))
    assert relearned.image_size == 2
    print("Whole-fiber filters: correct; hidden restrictions: fractional and integral wrong-answer examples checked")


def violation_counts(domain, relation):
    """Exactly the three counterexample predicates in the arithmetic proof."""
    reflexive = sum(not relation(u, u) for u in domain)
    symmetric = sum(relation(u, v) and not relation(v, u) for u, v in product(domain, repeat=2))
    transitive = sum(relation(u, v) and relation(v, w) and not relation(u, w)
                     for u, v, w in product(domain, repeat=3))
    return reflexive, symmetric, transitive


def check_equivalence_predicates():
    domain = tuple(range(-2, 3))
    square_equal = lambda u, v: u * u == v * v
    assert violation_counts(domain, square_equal) == (0, 0, 0)
    fibers = Counter(u * u for u in domain)
    spectrum = check_reconstruction(fibers)
    assert spectrum.degree == 2 and spectrum.image_size == 3
    assert recover_histogram(spectrum) == {1: 1, 2: 2}
    for order in range(1, 6):
        star_count = sum(all(square_equal(replica[0], u) for u in replica[1:])
                         for replica in product(domain, repeat=order))
        assert star_count == sum(size ** order for size in fibers.values())

    # All these relations have quantifier-free polynomial sign descriptions.
    assert violation_counts(domain, lambda u, v: u <= v) == (0, 10, 0)
    assert violation_counts(domain, lambda u, v: (u - v) ** 2 <= 1) == (0, 0, 6)
    nonreflexive = violation_counts(domain, lambda u, v: u != v)
    assert nonreflexive == (5, 0, 20)
    assert violation_counts((), lambda u, v: False) == (0, 0, 0)
    empty = reconstruct(lambda j: 0)
    assert empty.degree == 0 and empty.image_size == 0
    print("Equivalence tests: square classes, nonsymmetry, nontransitivity, nonreflexivity, and empty domain checked")


def check_comparison_preservation_and_unsigned_arithmetic():
    # A concrete compression witness, not an implementation of Frank--Tardos.
    # The lower-order term varies by at most 24 on this box, so replacing a
    # positive leading coefficient M>=25 by 25 preserves ALL pair comparisons.
    local_points = list(product(range(-2, 3), repeat=2))
    original_coefficient = 2 ** 1000 + 17
    offset = (2 ** 200, -(2 ** 250))

    def value(point, coefficient):
        x, y = point
        return coefficient * (x * x - y * y) + x ** 3 - 2 * y

    for point in local_points:
        translated = (point[0] + offset[0], point[1] + offset[1])
        recovered = (translated[0] - offset[0], translated[1] - offset[1])
        assert recovered == point
        assert sign(value(point, original_coefficient)) == sign(value(point, 25))
    for left, right in product(local_points, repeat=2):
        assert sign(value(left, original_coefficient) - value(right, original_coefficient)) == sign(
            value(left, 25) - value(right, 25)
        )

    # On nonnegative translated coordinates the positive and negative parts
    # use unsigned arithmetic. Equality is a cross-addition equality.
    points = list(product(range(5), repeat=2))

    def parts(point):
        u, v = point
        positive = u ** 3 + 3 * u * v + 9
        negative = 5 * u * u + 2 * v * v + 7 * v
        return positive, negative

    for point in points:
        positive, negative = parts(point)
        assert sign(positive - negative) == ((positive > negative) - (positive < negative))
    for left, right in product(points, repeat=2):
        p_left, n_left = parts(left)
        p_right, n_right = parts(right)
        assert (p_left - n_left == p_right - n_right) == (p_left + n_right == p_right + n_left)
    print("Coefficient/offset comparison invariant: 25 points and 625 pairs checked with 1001-bit coefficient")
    print("Unsigned positive/negative evaluation and cross-addition equality: exact")


def run():
    domain = check_cubic_example()
    check_thickened_examples(domain)
    check_visible_and_hidden_filters()
    check_equivalence_predicates()
    check_comparison_preservation_and_unsigned_arithmetic()
    print("All arithmetic checks passed.")


if __name__ == "__main__":
    run()

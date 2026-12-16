"""Recover an integer completion spectrum from exact positive moments.

This is a standard-library reference implementation for modest examples.
It validates the algebraic reduction; it does not implement a fast #SAT
algorithm or the imported asymptotic counting theorem. In particular, the
Sturm routines use exact rational arithmetic with primitive normalization,
not a highly optimized subresultant implementation.

Polynomials are tuples of coefficients in increasing degree order. Sturm
remainders are normalized by POSITIVE factors only. Making every remainder
monic is incorrect because it can change the sign variations.
"""

from fractions import Fraction
from math import gcd, lcm
from typing import NamedTuple

from moments import IndicatorResult, evaluate, solve_linear


def _rational(value):
    if not isinstance(value, (int, Fraction)):
        raise TypeError("integer spectrum recovery requires exact rational data")
    return Fraction(value)


def _trim(coefficients):
    values = [_rational(c) for c in coefficients]
    if not values:
        return (Fraction(0),)
    while len(values) > 1 and values[-1] == 0:
        values.pop()
    return tuple(values)


def _zero(poly):
    return len(poly) == 1 and poly[0] == 0


def _positive_primitive(coefficients):
    """Multiply a rational polynomial by a positive scalar to make it primitive."""
    poly = _trim(coefficients)
    if _zero(poly):
        return (0,)
    denominator = 1
    for coefficient in poly:
        denominator = lcm(denominator, coefficient.denominator)
    integers = [int(coefficient * denominator) for coefficient in poly]
    content = 0
    for coefficient in integers:
        content = gcd(content, abs(coefficient))
    # Both denominator and content are strictly positive. No sign flips.
    return tuple(coefficient // content for coefficient in integers)


def _derivative(poly):
    return _trim(i * poly[i] for i in range(1, len(poly)))


def _remainder(dividend, divisor):
    a = list(_trim(dividend))
    b = _trim(divisor)
    if _zero(b):
        raise ZeroDivisionError("zero polynomial divisor")
    while len(a) >= len(b) and not _zero(a):
        offset = len(a) - len(b)
        factor = a[-1] / b[-1]
        for i, coefficient in enumerate(b):
            a[offset + i] -= factor * coefficient
        while len(a) > 1 and a[-1] == 0:
            a.pop()
    return _trim(a)


def _multiply(a, b):
    a, b = _trim(a), _trim(b)
    answer = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            answer[i + j] += ai * bj
    return _trim(answer)


def sturm_sequence(coefficients):
    """An exact signed Sturm chain, with positive primitive normalization.

    The last polynomial is constant precisely for squarefree nonconstant
    input. Repeated roots are allowed here but rejected by integer_roots.
    """
    first = _positive_primitive(coefficients)
    if _zero(first):
        raise ValueError("the zero polynomial has no finite root spectrum")
    if len(first) == 1:
        return (first,)
    second = _positive_primitive(_derivative(first))
    sequence = [first, second]
    while True:
        remainder = _remainder(sequence[-2], sequence[-1])
        if _zero(remainder):
            break
        sequence.append(_positive_primitive(-c for c in remainder))
    return tuple(sequence)


def sign_variations(sequence, x):
    """Count adjacent sign changes after deleting zero evaluations."""
    signs = []
    for poly in sequence:
        value = evaluate(poly, _rational(x))
        if value:
            signs.append(1 if value > 0 else -1)
    return sum(a != b for a, b in zip(signs, signs[1:]))


class IsolationStats(NamedTuple):
    degree: int
    upper_bound: int
    occupied_intervals: int
    split_nodes: int
    sturm_evaluations: int
    maximum_depth: int


def integer_roots(coefficients, upper_bound):
    """Return all positive integer roots, promised to lie in [1, upper_bound].

    The promise is checked: the polynomial must be squarefree, have all of
    its roots in the range, and have only integer roots. No scan of the
    upper_bound possibilities occurs. Each occupied interval is bisected.
    With degree D and b=ceil(log2(upper_bound)), at most D*(b+1) occupied
    intervals are visited, and at most 2+D*b half-integer evaluations occur.
    """
    if not isinstance(upper_bound, int) or upper_bound < 1:
        raise ValueError("upper_bound must be a positive integer")
    poly = _trim(coefficients)
    if _zero(poly):
        raise ValueError("zero polynomial")
    degree = len(poly) - 1
    if degree == 0:
        return (), IsolationStats(0, upper_bound, 0, 0, 0, 0)
    sequence = sturm_sequence(poly)
    if len(sequence[-1]) != 1:
        raise ValueError("the spectrum polynomial must be squarefree")
    variations = {}

    def variation_at(twice_endpoint):
        if twice_endpoint not in variations:
            point = Fraction(twice_endpoint, 2)
            if evaluate(poly, point) == 0:
                raise ValueError("a half-integer root violates the integer-root promise")
            variations[twice_endpoint] = sign_variations(sequence, point)
        return variations[twice_endpoint]

    left_variation = variation_at(1)  # 1/2
    right_variation = variation_at(2 * upper_bound + 1)
    if left_variation - right_variation != degree:
        raise ValueError("not all roots are distinct positive reals within the bound")
    # Stack entries store the two endpoint variations to reuse them.
    stack = [(1, upper_bound, degree, left_variation, right_variation, 0)]
    roots = []
    visited = splits = maximum_depth = 0
    while stack:
        low, high, count, v_low, v_high, depth = stack.pop()
        visited += 1
        maximum_depth = max(maximum_depth, depth)
        if count <= 0 or count != v_low - v_high:
            raise ArithmeticError("inconsistent Sturm interval count")
        if low == high:
            if count != 1 or evaluate(poly, low) != 0:
                raise ValueError("a noninteger root violates the integer-root promise")
            roots.append(low)
            continue
        splits += 1
        middle = (low + high) // 2
        v_middle = variation_at(2 * middle + 1)
        left_count = v_low - v_middle
        right_count = v_middle - v_high
        if min(left_count, right_count) < 0 or left_count + right_count != count:
            raise ArithmeticError("inconsistent Sturm split")
        # Push right first, so emitted roots are in increasing order.
        if right_count:
            stack.append((middle + 1, high, right_count, v_middle, v_high, depth + 1))
        if left_count:
            stack.append((low, middle, left_count, v_low, v_middle, depth + 1))
    bits = (upper_bound - 1).bit_length()
    if len(roots) != degree or visited > degree * (bits + 1):
        raise ArithmeticError("root isolation invariant failed")
    if maximum_depth > bits or len(variations) > 2 + degree * bits:
        raise ArithmeticError("root isolation exceeded its interval bound")
    return tuple(roots), IsolationStats(
        degree, upper_bound, visited, splits, len(variations), maximum_depth
    )


def annihilator_from_indicator(result: IndicatorResult):
    """Return the monic polynomial proportional to 1-q."""
    q = tuple(_rational(c) for c in result.coefficients)
    if not q or q[0] != 0 or len(q) != result.distinct + 1:
        raise ValueError("invalid positive-support indicator shape")
    poly = [1 - q[0]] + [-c for c in q[1:]]
    if poly[-1] == 0:
        raise ValueError("indicator has smaller degree than its stated spectrum")
    lead = poly[-1]
    return tuple(c / lead for c in poly)


class SpectrumResult(NamedTuple):
    levels: tuple
    multiplicities: tuple
    annihilator: tuple
    isolation: IsolationStats

    def histogram(self):
        return dict(zip(self.levels, self.multiplicities))


def recover_spectrum(result: IndicatorResult, hidden_bits: int):
    """Recover positive integer fiber sizes and their integer frequencies.

    Every needed moment already occurs in IndicatorResult.queried. The
    hidden_bits argument bounds each completion count by 2**hidden_bits.
    All recorded moments are checked after recovery, not merely the first D.
    """
    if not isinstance(hidden_bits, int) or hidden_bits < 0:
        raise ValueError("hidden_bits must be a nonnegative integer")
    polynomial = annihilator_from_indicator(result)
    levels, stats = integer_roots(polynomial, 1 << hidden_bits)
    if len(levels) != result.distinct:
        raise ValueError("annihilator degree and spectrum disagree")
    if not levels:
        if result.count != 0 or any(value != 0 for value in result.queried.values()):
            raise ValueError("inconsistent empty spectrum")
        return SpectrumResult((), (), polynomial, stats)
    d = len(levels)
    missing = [t for t in range(1, d + 1) if t not in result.queried]
    if missing:
        raise ValueError("the reconstruction did not retain all required moments")
    matrix = [[a ** t for a in levels] for t in range(1, d + 1)]
    weights = solve_linear(matrix, [_rational(result.queried[t]) for t in range(1, d + 1)])
    if any(h.denominator != 1 or h <= 0 for h in weights):
        raise ValueError("the moments do not have positive integer multiplicities")
    multiplicities = tuple(int(h) for h in weights)
    if sum(multiplicities) != result.count:
        raise ValueError("recovered multiplicities disagree with the projected count")
    for t, value in result.queried.items():
        if sum(h * a ** t for a, h in zip(levels, multiplicities)) != value:
            raise ValueError("recovered spectrum disagrees with a recorded moment")
    return SpectrumResult(levels, multiplicities, polynomial, stats)


def selected_level_filter(spectrum: SpectrumResult, selected_levels):
    """Degree-at-most-D indicator on {0} union the positive spectrum.

    Selected levels absent from the spectrum contribute zero. Zero itself
    is supported as a selected level, but evaluating its count requires the
    visible universe size in count_filtered. This is not the positive zeroth
    moment that the reconstruction deliberately avoids.
    """
    selected = set(selected_levels)
    if any(not isinstance(a, int) or a < 0 for a in selected):
        raise ValueError("selected levels must be nonnegative integers")
    nodes = (0,) + spectrum.levels
    answer = [Fraction(0)] * len(nodes)
    for a in nodes:
        if a not in selected:
            continue
        term = (Fraction(1),)
        denominator = 1
        for b in nodes:
            if b != a:
                term = _multiply(term, (-b, 1))
                denominator *= a - b
        for i, coefficient in enumerate(term):
            answer[i] += coefficient / denominator
    return tuple(answer)


def exact_level_filter(spectrum: SpectrumResult, level: int):
    """Indicator for one completion count, e.g. level=2**m for universal truth."""
    return selected_level_filter(spectrum, (level,))


def count_filtered(coefficients, moment_callable, universe_size=None):
    """Apply a global filter to moments of any visible restriction.

    When the filter is nonzero at zero, universe_size must be the number of
    all visible words in that restriction, including words with no witness.
    For an r-bit prefix of n visible bits this is 2**(n-r).
    """
    poly = tuple(_rational(c) for c in coefficients)
    if not poly:
        raise ValueError("empty polynomial")
    if poly[0] and universe_size is None:
        raise ValueError("a filter selecting zero needs the visible universe size")
    if universe_size is not None:
        if not isinstance(universe_size, int) or universe_size < 0:
            raise ValueError("universe_size must be a nonnegative integer")
    total = poly[0] * (0 if universe_size is None else universe_size)
    for t, coefficient in enumerate(poly[1:], 1):
        if coefficient:
            total += coefficient * _rational(moment_callable(t))
    return total

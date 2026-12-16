"""Exact reconstruction of a finite spectrum of positive fiber cardinalities.

The algorithms in this module consume exact positive moments

    p(j) = sum_x a(x)**j, j >= 1,

where every a(x) is a nonnegative integer.  They do not enumerate x, hidden
witnesses, candidate fiber cardinalities, or an integer interval.  A caller can
implement p(j), for example, by counting a CNF with j hidden copies sharing the
visible variables.  The small companion checks use explicit histograms only as
an independent source of exact moments.

All arithmetic is rational or integer.  No floating-point rank test is used.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from math import gcd, lcm
from typing import Callable, Iterable, Sequence


class SpectrumBoundExceeded(ValueError):
    """The exact certificate shows that a requested degree cap is too small."""


@dataclass(frozen=True)
class Spectrum:
    """A recovered spectrum certificate, without requiring its roots.

    ``annihilator[j]`` is the coefficient of z**j in the monic polynomial Q.
    ``positive_moments[j-1]`` is p(j).  For a nonempty spectrum of degree t,
    reconstruction records p(1), ..., p(2*t+1).  Its final residual is exactly
    sum_x a(x)*Q(a(x))**2 = 0.  The empty case records only p(1) = 0.
    """

    degree: int
    annihilator: tuple[Fraction, ...]
    image_size: int
    positive_moments: tuple[int, ...]
    residual: Fraction

    def moment(self, order: int) -> int:
        """Read one of the positive moments retained in the certificate."""
        if order < 1 or order > len(self.positive_moments):
            raise IndexError("The requested positive moment is not recorded")
        return self.positive_moments[order - 1]


def _count(value: object) -> int:
    if not isinstance(value, int) or isinstance(value, bool) or value < 0:
        raise ValueError("A counting moment must be a nonnegative integer")
    return value


def _integer(value: Fraction, name: str, *, positive: bool = False) -> int:
    value = Fraction(value)
    if value.denominator != 1 or value < (1 if positive else 0):
        raise ValueError(f"{name} must be an {'positive' if positive else 'nonnegative'} integer")
    return value.numerator


def solve_many(
    matrix: Sequence[Sequence[int | Fraction]],
    right: Sequence[Sequence[int | Fraction]],
) -> list[list[Fraction]]:
    """Solve A X = B over Q by exact Gaussian elimination.

    A must be square and nonsingular.  B is supplied by rows and may have
    several columns.  This is deliberately a transparent reference routine;
    fraction-free elimination can be substituted without changing the API.
    """
    n = len(matrix)
    if any(len(row) != n for row in matrix) or len(right) != n:
        raise ValueError("Incompatible matrix dimensions")
    width = len(right[0]) if n else 0
    if any(len(row) != width for row in right):
        raise ValueError("The right-hand matrix is ragged")
    a = [list(map(Fraction, matrix[i])) + list(map(Fraction, right[i]))
         for i in range(n)]
    for k in range(n):
        pivot = next((i for i in range(k, n) if a[i][k]), None)
        if pivot is None:
            raise ValueError("Singular matrix in exact reconstruction")
        if pivot != k:
            a[k], a[pivot] = a[pivot], a[k]
        scale = a[k][k]
        for j in range(k, n + width):
            a[k][j] /= scale
        for i in range(n):
            if i == k or not a[i][k]:
                continue
            scale = a[i][k]
            for j in range(k, n + width):
                a[i][j] -= scale * a[k][j]
    return [row[n:] for row in a]


def solve_linear(
    matrix: Sequence[Sequence[int | Fraction]],
    right: Sequence[int | Fraction],
) -> list[Fraction]:
    """Solve A x = b over Q."""
    return [row[0] for row in solve_many(matrix, [[v] for v in right])]


def reconstruct(
    moment: Callable[[int], int], *, max_degree: int | None = None
) -> Spectrum:
    """Recover the positive fiber spectrum and image size adaptively.

    If there are t distinct positive fiber sizes, this makes exactly 2*t+1
    moment calls, except that the empty case needs only p(1).  No upper bound
    on t or on the sizes is needed.  ``max_degree`` is an optional resource
    cap, not an assumed promise: exceeding it raises SpectrumBoundExceeded.

    At stage r, H[i,j] = p(i+j+1) is nonsingular.  Solving for a monic Q_r
    of degree r makes it orthogonal to 1,z,...,z**(r-1) with respect to the
    positive measure of mass a(x) at a(x).  Its squared norm vanishes
    exactly when r equals the number of distinct positive sizes.

    Correctness assumes the callback really supplies moments of one fixed
    finite nonnegative integer-valued function.  The checks here reject many
    inconsistent sequences but cannot validate an arbitrary infinite oracle.
    """
    if max_degree is not None and max_degree < 0:
        raise ValueError("A degree cap must be nonnegative")
    moments: list[int] = []

    def p(order: int) -> int:
        while len(moments) < order:
            moments.append(_count(moment(len(moments) + 1)))
        return moments[order - 1]

    if p(1) == 0:
        return Spectrum(0, (Fraction(1),), 0, tuple(moments), Fraction(0))
    if max_degree == 0:
        raise SpectrumBoundExceeded("The positive spectrum is nonempty")

    r = 1
    while True:
        p(2 * r + 1)
        h = [[p(i + j + 1) for j in range(r)] for i in range(r)]
        v = [p(r + i + 1) for i in range(r)]
        low = solve_linear(h, [-value for value in v])
        q = tuple(low) + (Fraction(1),)
        # The Schur complement equals the full quadratic expression for
        # sum_x a(x) Q_r(a(x))**2 because H*low = -v.
        residual = Fraction(p(2 * r + 1)) + sum(
            (low[i] * v[i] for i in range(r)), Fraction(0)
        )
        if residual < 0:
            raise ValueError("Negative squared norm: the supplied moments are inconsistent")
        if residual == 0:
            if not q[0]:
                raise ValueError("A positive spectrum cannot have zero as an annihilator root")
            if any(coefficient.denominator != 1 for coefficient in q):
                raise ValueError("The annihilator of integer fiber sizes must have integer coefficients")
            image = -sum((q[j] * p(j) for j in range(1, r + 1)), Fraction(0)) / q[0]
            size = _integer(image, "The reconstructed image size", positive=True)
            return Spectrum(r, q, size, tuple(moments), residual)
        if max_degree is not None and r >= max_degree:
            raise SpectrumBoundExceeded(f"The spectrum has more than {max_degree} positive values")
        r += 1


def projector_coefficients(spectrum: Spectrum) -> tuple[Fraction, ...]:
    """Return P(z)=1-Q(z)/Q(0), which is 0 at zero and 1 on the spectrum."""
    q = spectrum.annihilator
    return (Fraction(0),) + tuple(-q[j] / q[0] for j in range(1, len(q)))


def count_filtered(spectrum: Spectrum, moment: Callable[[int], int]) -> int:
    """Count visible points in a filter using the already learned projector.

    ``moment(j)`` must sum a(x)**j over the filtered visible points.  A filter
    may remove visible points but must not change their hidden completion
    counts.  In particular, restricting hidden variables is not allowed here.
    The function makes t calls, where t is the global spectrum size.
    """
    p = projector_coefficients(spectrum)
    value = sum((p[j] * _count(moment(j)) for j in range(1, len(p))), Fraction(0))
    return _integer(value, "The filtered image size")


def _trim(poly: Sequence[int | Fraction]) -> tuple[Fraction, ...]:
    result = list(map(Fraction, poly))
    while result and result[-1] == 0:
        result.pop()
    return tuple(result)


def evaluate(poly: Sequence[int | Fraction], value: int | Fraction) -> Fraction:
    """Evaluate an ascending-coefficient polynomial exactly by Horner's rule."""
    result = Fraction(0)
    value = Fraction(value)
    for coefficient in reversed(poly):
        result = result * value + coefficient
    return result


def _primitive(poly: Sequence[int | Fraction]) -> tuple[Fraction, ...]:
    """Clear denominators and divide by positive content, preserving signs."""
    poly = _trim(poly)
    if not poly:
        return ()
    denominator = 1
    for coefficient in poly:
        denominator = lcm(denominator, coefficient.denominator)
    integers = [int(coefficient * denominator) for coefficient in poly]
    content = 0
    for coefficient in integers:
        content = gcd(content, abs(coefficient))
    return tuple(Fraction(coefficient // content) for coefficient in integers)


def _remainder(
    dividend: Sequence[int | Fraction], divisor: Sequence[int | Fraction]
) -> tuple[Fraction, ...]:
    remainder = list(_trim(dividend))
    divisor = _trim(divisor)
    if not divisor:
        raise ZeroDivisionError("Zero polynomial divisor")
    while len(remainder) >= len(divisor):
        factor = remainder[-1] / divisor[-1]
        offset = len(remainder) - len(divisor)
        for j, coefficient in enumerate(divisor):
            remainder[offset + j] -= factor * coefficient
        while remainder and not remainder[-1]:
            remainder.pop()
    return tuple(remainder)


def _sturm_sequence(poly: Sequence[int | Fraction]) -> tuple[tuple[Fraction, ...], ...]:
    p = _primitive(poly)
    if len(p) <= 1:
        return (p,)
    derivative = _primitive([j * p[j] for j in range(1, len(p))])
    sequence = [p, derivative]
    while True:
        remainder = _remainder(sequence[-2], sequence[-1])
        if not remainder:
            break
        sequence.append(_primitive([-coefficient for coefficient in remainder]))
    if len(sequence[-1]) != 1:
        raise ValueError("The annihilator must be square-free")
    return tuple(sequence)


def positive_integer_roots(
    poly: Sequence[int | Fraction], *, upper_bound: int | None = None
) -> tuple[int, ...]:
    """Recover all roots, certifying they are distinct positive integers.

    Uses Sturm variation counts and an iterative bisection of integer intervals
    with half-integer endpoints.  No range of candidate integers is allocated
    or scanned.  If there are t roots in [1,U], only O(t log(U+1)) interval
    nodes containing roots and their empty siblings are visited.  Without a
    supplied U a Cauchy coefficient bound is used.

    A polynomial with a repeated, nonreal, nonintegral, nonpositive, or
    out-of-bound root raises ValueError.  A nonzero constant has no roots.
    """
    p = _trim(poly)
    if not p:
        raise ValueError("The zero polynomial has no finite root list")
    degree = len(p) - 1
    if degree == 0:
        return ()
    if upper_bound is None:
        largest = max(abs(coefficient / p[-1]) for coefficient in p[:-1])
        upper_bound = 1 + (largest.numerator + largest.denominator - 1) // largest.denominator
    if not isinstance(upper_bound, int) or upper_bound < 1:
        raise ValueError("The positive root bound must be a positive integer")
    sequence = _sturm_sequence(p)
    cache: dict[int, int] = {}

    def variations(twice_point: int) -> int:
        # Only half-integers are queried; integer roots never lie at endpoints.
        if twice_point in cache:
            return cache[twice_point]
        point = Fraction(twice_point, 2)
        if evaluate(p, point) == 0:
            raise ValueError("A root is a nonintegral half-integer")
        signs = []
        for member in sequence:
            value = evaluate(member, point)
            if value:
                signs.append(1 if value > 0 else -1)
        value = sum(signs[i] != signs[i - 1] for i in range(1, len(signs)))
        cache[twice_point] = value
        return value

    left = variations(1)
    right = variations(2 * upper_bound + 1)
    if left - right != degree:
        raise ValueError("Not all roots are distinct and inside the positive integer bound")
    stack = [(1, upper_bound, left, right)]
    roots: list[int] = []
    while stack:
        lo, hi, v_lo, v_hi = stack.pop()
        count = v_lo - v_hi
        if count == 0:
            continue
        if count < 0:
            raise ValueError("Invalid Sturm variation order")
        if lo == hi:
            if count != 1 or evaluate(p, lo) != 0:
                raise ValueError("A recovered real root is not an integer")
            roots.append(lo)
            continue
        middle = (lo + hi) // 2
        v_middle = variations(2 * middle + 1)
        # Push the right half first so that the left half is processed first.
        if v_middle != v_hi:
            stack.append((middle + 1, hi, v_middle, v_hi))
        if v_lo != v_middle:
            stack.append((lo, middle, v_lo, v_middle))
    if len(roots) != degree:
        raise ValueError("The certified root count does not match the degree")
    return tuple(roots)


def recover_histogram(
    spectrum: Spectrum,
    *,
    domain_size: int | None = None,
    upper_bound: int | None = None,
) -> dict[int, int]:
    """Return {fiber cardinality: number of visible points having that size}.

    Supplying the visible domain size includes its zero-fiber entry, even if
    the entry is zero.  Otherwise only positive sizes are returned.  Roots are
    recovered by exact Sturm isolation, then multiplicities by a Vandermonde
    solve.  All retained moments are checked against the recovered histogram.
    """
    if domain_size is not None:
        domain_size = _count(domain_size)
        if domain_size < spectrum.image_size:
            raise ValueError("The visible domain is smaller than the image")
    roots = positive_integer_roots(spectrum.annihilator, upper_bound=upper_bound)
    t = spectrum.degree
    if len(roots) != t:
        raise ValueError("The annihilator degree and spectrum degree differ")
    matrix = [[a ** j for a in roots] for j in range(1, t + 1)]
    weights = solve_linear(matrix, [spectrum.moment(j) for j in range(1, t + 1)])
    result = {a: _integer(c, "A histogram multiplicity", positive=True)
              for a, c in zip(roots, weights)}
    if sum(result.values()) != spectrum.image_size:
        raise ValueError("The histogram and image cardinalities differ")
    for j, expected in enumerate(spectrum.positive_moments, 1):
        if sum(count * a ** j for a, count in result.items()) != expected:
            raise ValueError("The histogram does not reproduce every retained moment")
    if domain_size is not None:
        result[0] = domain_size - spectrum.image_size
    return dict(sorted(result.items()))


def interpolation_coefficients(
    nodes: Sequence[int], values: Sequence[int | Fraction]
) -> tuple[Fraction, ...]:
    """Interpolate arbitrary values on distinct integer nodes over Q.

    The returned ascending polynomial has degree below len(nodes).  Including
    zero among the nodes allows the caller to construct exact indicators for
    any selection of fiber sizes, as well as other statistics of those sizes.
    """
    if len(nodes) != len(values) or len(set(nodes)) != len(nodes):
        raise ValueError("Interpolation nodes must be distinct and match the values")
    matrix = [[a ** j for j in range(len(nodes))] for a in nodes]
    return tuple(solve_linear(matrix, values))


def joint_histogram(
    left: Spectrum,
    right: Spectrum,
    mixed_moment: Callable[[int, int], int],
    *,
    domain_size: int,
    left_upper_bound: int | None = None,
    right_upper_bound: int | None = None,
) -> dict[tuple[int, int], int]:
    """Recover the joint histogram of two functions on one visible domain.

    ``mixed_moment(i,j)`` means sum_x a(x)**i * b(x)**j.  The callback is
    called only when both orders are positive: marginal moments are already
    recorded in ``left`` and ``right``, and the (0,0) entry is ``domain_size``.
    Thus the extra calls are exactly left.degree * right.degree.  The convention
    a**0 = 1 includes a=0.  The full returned table includes zero-size rows and
    columns, and also its zero entries.

    If A[i,a] = a**i and B[j,b] = b**j are Vandermonde matrices on the two
    spectra augmented with zero, the moment table is A C B^T.  Two exact
    linear solves recover C.  No joint spectrum discovery is necessary.
    """
    domain_size = _count(domain_size)
    if max(left.image_size, right.image_size) > domain_size:
        raise ValueError("A marginal image exceeds the common visible domain")
    a_nodes = (0,) + positive_integer_roots(left.annihilator, upper_bound=left_upper_bound)
    b_nodes = (0,) + positive_integer_roots(right.annihilator, upper_bound=right_upper_bound)
    na, nb = len(a_nodes), len(b_nodes)
    moments: list[list[int]] = []
    for i in range(na):
        row = []
        for j in range(nb):
            if i == 0 and j == 0:
                value = domain_size
            elif i == 0:
                value = right.moment(j)
            elif j == 0:
                value = left.moment(i)
            else:
                value = _count(mixed_moment(i, j))
            row.append(value)
        moments.append(row)
    a_matrix = [[a ** i for a in a_nodes] for i in range(na)]
    b_matrix = [[b ** j for b in b_nodes] for j in range(nb)]
    intermediate = solve_many(a_matrix, moments)
    transposed = solve_many(b_matrix, [list(row) for row in zip(*intermediate)])
    table = [list(row) for row in zip(*transposed)]
    result = {
        (a, b): _integer(table[i][j], "A joint histogram multiplicity")
        for i, a in enumerate(a_nodes)
        for j, b in enumerate(b_nodes)
    }
    if sum(result.values()) != domain_size:
        raise ValueError("The joint histogram does not have the visible domain size")
    return result


def total_variation(
    histogram: dict[tuple[int, int], int], left_total: int, right_total: int
) -> Fraction:
    """Compute exact TV from a joint histogram of nonnegative weights.

    For uniform-input circuits, left_total and right_total are their numbers
    of input strings.  More generally they are the respective sums of fiber
    cardinalities.  Both must be positive.  The histogram is checked to have
    the requested marginal total masses.
    """
    if not isinstance(left_total, int) or not isinstance(right_total, int) or min(left_total, right_total) < 1:
        raise ValueError("Both distribution normalizers must be positive integers")
    if sum(count * a for (a, _), count in histogram.items()) != left_total:
        raise ValueError("The left distribution normalizer is inconsistent")
    if sum(count * b for (_, b), count in histogram.items()) != right_total:
        raise ValueError("The right distribution normalizer is inconsistent")
    value = sum((count * abs(Fraction(a, left_total) - Fraction(b, right_total))
                 for (a, b), count in histogram.items()), Fraction(0)) / 2
    if not 0 <= value <= 1:
        raise ValueError("Invalid total variation distance")
    return value

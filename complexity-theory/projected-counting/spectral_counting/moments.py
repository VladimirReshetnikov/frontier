"""Exact reconstruction from positive power moments.

This is a small reference implementation of the algebraic reduction. It does
not implement a fast counting or tensor-contraction theorem. The oracle must
return M_t = sum_a h_a * a**t for finitely many distinct a > 0 and h_a > 0.
Python integers are promoted to exact rationals. Custom exact characteristic
zero field elements are also accepted when they implement arithmetic with
integers/Fractions and equality to zero. No floating point is used.
"""

from fractions import Fraction
from typing import Callable, NamedTuple


def exact(value):
    if isinstance(value, (float, complex)):
        raise TypeError("floating-point moments are not accepted")
    return Fraction(value) if isinstance(value, (int, Fraction)) else value


def matrix_rank(rows):
    """Rank by exact elimination, for modest reference instances."""
    a = [[exact(x) for x in row] for row in rows]
    if not a:
        return 0
    width = len(a[0])
    if any(len(row) != width for row in a):
        raise ValueError("ragged matrix")
    rank = 0
    for col in range(width):
        pivot = next((i for i in range(rank, len(a)) if a[i][col] != 0), None)
        if pivot is None:
            continue
        a[rank], a[pivot] = a[pivot], a[rank]
        value = a[rank][col]
        for j in range(col, width):
            a[rank][j] /= value
        for i in range(rank + 1, len(a)):
            factor = a[i][col]
            if factor != 0:
                for j in range(col, width):
                    a[i][j] -= factor * a[rank][j]
        rank += 1
        if rank == len(a):
            break
    return rank


def solve_linear(rows, rhs):
    """Solve a nonsingular square rational system."""
    n = len(rows)
    if len(rhs) != n or any(len(row) != n for row in rows):
        raise ValueError("expected a square system")
    a = [[exact(x) for x in row] + [exact(b)] for row, b in zip(rows, rhs)]
    for col in range(n):
        pivot = next((i for i in range(col, n) if a[i][col] != 0), None)
        if pivot is None:
            raise ValueError("singular system")
        a[col], a[pivot] = a[pivot], a[col]
        value = a[col][col]
        for j in range(col, n + 1):
            a[col][j] /= value
        for i in range(n):
            if i == col:
                continue
            factor = a[i][col]
            if factor != 0:
                for j in range(col, n + 1):
                    a[i][j] -= factor * a[col][j]
    return tuple(row[-1] for row in a)


def evaluate(coefficients, x):
    value = 0
    x = exact(x)
    for c in reversed(coefficients):
        value = value * x + c
    return value


class IndicatorResult(NamedTuple):
    distinct: int
    coefficients: tuple
    count: object
    queried: dict


def positive_indicator(moment_callable: Callable, max_distinct=None):
    """Return (D, q, total positive mass, {queried index: exact moment}).

    q[0] is zero and q(a)=1 at every positive atom. Without a supplied cap,
    this queries exactly M_1,...,M_(2D+1), including M_1 for the empty case.
    If max_distinct is a *promised* upper bound B>=1, at most 2B moments
    are queried (or fewer if the rank drop is found earlier). B=0 is checked
    by querying M_1. A false bound is not generally detectable from the
    available moments and is outside this function's contract.
    """
    if max_distinct is not None:
        if not isinstance(max_distinct, int) or max_distinct < 0:
            raise ValueError("max_distinct must be a nonnegative integer")
    cache = {}

    def moment(t):
        if t < 1:
            raise ValueError("zero-th moment is deliberately unavailable")
        if t not in cache:
            cache[t] = exact(moment_callable(t))
        return cache[t]

    first = moment(1)
    if isinstance(first, (int, Fraction)) and first < 0:
        raise ValueError("a positive measure has nonnegative first moment")
    if first == 0:
        return IndicatorResult(0, (Fraction(0),), Fraction(0), dict(cache))
    if max_distinct == 0:
        raise ValueError("nonzero first moment contradicts the zero-atom cap")
    d = 1
    while max_distinct is None or d < max_distinct:
        # Ensure that every query index is recorded in increasing order.
        moment(2 * d)
        moment(2 * d + 1)
        hankel = [[moment(i + j + 1) for j in range(d + 1)]
                  for i in range(d + 1)]
        rank = matrix_rank(hankel)
        if rank == d:
            break
        if rank != d + 1:
            raise ValueError("moments violate the required positive-measure rank law")
        d += 1
    for t in range(1, 2 * d + 1):
        moment(t)
    gram = [[moment(i + j) for j in range(1, d + 1)]
            for i in range(1, d + 1)]
    vector = [moment(i) for i in range(1, d + 1)]
    positive = solve_linear(gram, vector)
    coefficients = (Fraction(0),) + positive
    count = sum((positive[i - 1] * moment(i) for i in range(1, d + 1)), 0)
    return IndicatorResult(d, coefficients, count, dict(sorted(cache.items())))


def restricted_count(coefficients, restricted_moment):
    """Reuse a global indicator when restrictions only discard visible items."""
    if not coefficients or coefficients[0] != 0:
        raise ValueError("an indicator must have constant coefficient zero")
    return sum((c * exact(restricted_moment(t))
                for t, c in enumerate(coefficients[1:], 1)), 0)


def support_residual(coefficients, moment_callable):
    """Compute sum_a h_a * a * (1-q(a))**2, using through M_(2D+1).

    For a positive real measure this is zero exactly when q equals one on
    its support. It gives an exact additional certificate. Under an unknown-D
    reconstruction every required moment was already queried. Under a promised
    known cap this asks for one extra moment beyond the 2D-moment bound.
    """
    if not coefficients or coefficients[0] != 0:
        raise ValueError("an indicator must have constant coefficient zero")
    cache = {}

    def moment(t):
        if t not in cache:
            cache[t] = exact(moment_callable(t))
        return cache[t]

    answer = moment(1)
    for i, ci in enumerate(coefficients[1:], 1):
        answer -= 2 * ci * moment(i + 1)
        for j, cj in enumerate(coefficients[1:], 1):
            answer += ci * cj * moment(i + j + 1)
    return answer


def histogram_moment(histogram):
    """Exact finite oracle; zero atoms are ignored."""
    atoms = {exact(a): exact(h) for a, h in histogram.items() if a and h}
    if any(a <= 0 or h <= 0 for a, h in atoms.items()):
        raise ValueError("positive atoms and masses are required")
    return lambda t: sum((h * a ** t for a, h in atoms.items()), Fraction(0))

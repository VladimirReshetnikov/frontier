#!/usr/bin/env python3
"""Exact finite checks for sparse recovery of Dedekind zeta zeros.

All coefficients use fractions.Fraction. The first check works with the
shift multipliers exp(h*lambda) themselves, using rational test values.
These checks exercise algebraic identities only. The contour estimates
and the recovery of an infinite spectrum are proved in the manuscript.
"""

from fractions import Fraction as F
from itertools import permutations


def multiply(p, q, degree=None):
    """Multiply ascending-coefficient polynomials, with optional truncation."""
    size = len(p) + len(q) - 1
    if degree is not None:
        size = min(size, degree + 1)
    product = [F(0)] * size
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            if i + j < size:
                product[i + j] += a * b
    return product


def evaluate(polynomial, x):
    value = F(0)
    for coefficient in reversed(polynomial):
        value = value * x + coefficient
    return value


def conjugate_sequence(x, y, length):
    """Return (x+iy)^j + (x-iy)^j for j from zero through length-1."""
    values = [F(2), 2 * x]
    for _ in range(2, length):
        values.append(2 * x * values[-1] - (x * x + y * y) * values[-2])
    return values[:length]


def check_annihilator():
    target = F(5, 4)
    target_amplitude = F(-7, 9)
    gap = F(1, 10**8)
    close = target + gap
    other = F(6, 7)
    x, y = F(17, 16), F(1, 11)
    # The quadratic has the Gaussian-rational conjugate roots x +/- iy.
    polynomial = multiply([-close, F(1)], [-other, F(1)])
    polynomial = multiply(polynomial, [x * x + y * y, -2 * x, F(1)])
    multiplier = evaluate(polynomial, target)
    assert multiplier == -gap * (target - other) * ((target - x)**2 + y**2)
    assert multiplier != 0

    length = 14
    pair = conjugate_sequence(x, y, length)
    # Large nuisance amplitudes, including a nearly coincident competitor.
    samples = [target_amplitude * target**j + F(10**12) * close**j
               - F(23, 3) * other**j + F(47, 13) * pair[j]
               for j in range(length)]
    for j in range(length - len(polynomial) + 1):
        isolated = sum(a * samples[j + k] for k, a in enumerate(polynomial))
        assert isolated == multiplier * target_amplitude * target**j
        block_max = max(abs(v) for v in samples[j:j + len(polynomial)])
        assert abs(isolated) <= sum(map(abs, polynomial)) * block_max
    print(f"Shift annihilator: degree {len(polynomial)-1}, gap {gap}, "
          f"target multiplier {multiplier}, all 10 offsets exact.")


def compose(g, h):
    return tuple(g[i] for i in h)


def fixed_cosets(group, subgroup, g):
    cosets = {frozenset(compose(h, c) for c in subgroup) for h in group}
    return sum(frozenset(compose(g, v) for v in coset) == coset
               for coset in cosets)


def check_group(name, group, expected_correction):
    identity = tuple(range(len(group[0])))
    assert {compose(g, h) for g in group for h in group} == set(group)
    involutions = [g for g in group if g != identity and compose(g, g) == identity]
    subgroups = [(identity, g) for g in involutions]
    r, n = len(subgroups), len(group)
    for g in group:
        tested = n * (compose(g, g) == identity)
        regular = n * (g == identity)
        from_subfields = 2 * sum(fixed_cosets(group, c, g) for c in subgroups)
        assert tested == from_subfields + (1 - r) * regular
    correction = F(1 + r, 2)
    assert correction == expected_correction
    print(f"{name}: permutation identity on {n} elements, "
          f"{r} involutions, central correction (1+{r})/2 = {correction}.")


def check_groups():
    check_group("C2", list(permutations(range(2))), F(1))
    klein = [(0, 1, 2, 3), (1, 0, 3, 2), (2, 3, 0, 1), (3, 2, 1, 0)]
    check_group("V4", klein, F(2))
    check_group("S3", list(permutations(range(3))), F(2))


def truncated_power(p, exponent, degree):
    result = [F(1)]
    for _ in range(exponent):
        result = multiply(result, p, degree)
    return result


def series_quotient(numerator, denominator, degree):
    """Coefficients of numerator / denominator through the specified degree."""
    result = []
    for k in range(degree + 1):
        coefficient = numerator[k] if k < len(numerator) else F(0)
        for i in range(1, min(k, len(denominator) - 1) + 1):
            coefficient -= denominator[i] * result[k - i]
        result.append(coefficient / denominator[0])
    return result


def check_central_reconstruction():
    # In the variable y = 1/s, remove the constant and s^n from W(s).
    # The remaining rational series is (1+y)^v ((1-y/2)/(1+3y/2))^m.
    degree = 3
    cases = 0
    for m in (0, 2, 4, 6, 10):
        for v in (0, 1, 2, 3, 8):
            numerator = multiply(truncated_power([F(1), F(1)], v, degree),
                                 truncated_power([F(1), F(-1, 2)], m, degree),
                                 degree)
            denominator = truncated_power([F(1), F(3, 2)], m, degree)
            u = series_quotient(numerator, denominator, degree)
            assert u[0] == 1
            u[0] -= 1
            square = multiply(u, u, degree)
            cube = multiply(square, u, degree)
            # log(1+u), with u having zero constant term.
            _, a1, a2, a3 = [u[j] - square[j] / 2 + cube[j] / 3
                              for j in range(degree + 1)]
            assert a1 == v - 2 * m and a2 == -a1 / 2
            assert a3 == F(v, 3) - F(7 * m, 6)
            recovered_m = 2 * (a1 / 3 - a3)
            assert recovered_m == m and a1 + 2 * recovered_m == v
            cases += 1
    print(f"Central order and complex signature: {cases} exact formal-series checks.")


if __name__ == "__main__":
    check_annihilator()
    check_groups()
    check_central_reconstruction()

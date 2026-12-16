#!/usr/bin/env python3
"""Reproduce the Bell-expansion calculations in the accompanying paper.

Dependencies: Python 3.10+, mpmath, sympy.
Run: python verify_bell.py

This program uses exact integer Bell numbers, exact symbolic coefficient
identities, and high-precision numerical comparisons. The numerical comparisons
are sanity checks, not proofs of asymptotic remainder bounds. The paper provides
the analytic proof.
"""

from __future__ import annotations

import argparse
from functools import lru_cache
import json
import math
from pathlib import Path

import mpmath as mp
import sympy as sp
from sympy.functions.combinatorial.numbers import stirling


@lru_cache(maxsize=None)
def profiles(weight: int) -> tuple[tuple[tuple[int, int], ...], ...]:
    """Return all (j,m_j) profiles with sum (j-2)m_j = weight."""
    if weight < 0:
        return ()
    if weight == 0:
        return ((),)
    answer: list[tuple[tuple[int, int], ...]] = []

    def visit(part: int, remaining: int, current: list[tuple[int, int]]) -> None:
        if part > weight:
            if remaining == 0:
                answer.append(tuple(current))
            return
        for count in range(remaining // part + 1):
            if count:
                current.append((part + 2, count))
            visit(part + 1, remaining - part * count, current)
            if count:
                current.pop()

    visit(1, weight, [])
    return tuple(answer)


def touchard_polynomial(j: int, r: sp.Expr) -> sp.Expr:
    return sp.Add(*(stirling(j, k, kind=2) * r**k for k in range(j + 1)))


def edgeworth_symbolic(
    weight: int, x: sp.Symbol, alpha: dict[int, sp.Expr]
) -> sp.Expr:
    """The finite Hermite multiindex rule for E_weight(x;r)."""
    result = sp.Integer(0)
    for profile in profiles(weight):
        degree = sum(j * count for j, count in profile)
        coefficient = sp.Integer(1)
        for j, count in profile:
            coefficient *= alpha[j] ** count / (
                sp.factorial(count) * sp.factorial(j) ** count
            )
        result += coefficient * sp.hermite_prob(degree, x)
    return sp.expand(result)


def gaussian_even_moment(degree: int) -> sp.Integer:
    """E[(i Z)^degree] for even degree and Z standard normal."""
    if degree % 2:
        return sp.Integer(0)
    if degree == 0:
        return sp.Integer(1)
    return (-1) ** (degree // 2) * sp.factorial2(degree - 1)


def rational_correction(order: int, h: sp.Expr, r: sp.Expr) -> sp.Expr:
    """Finite rational rule for C_order(h;r), with no square roots.

    Each summand has a + sum(j-2)m_j = 2*order and
    L = a + sum j*m_j. Its denominator contains T_2(r)^(L/2).
    """
    touchard = {
        j: touchard_polynomial(j, r) for j in range(2, 2 * order + 3)
    }
    t2 = touchard.get(2, r * (r + 1))
    result = sp.Integer(0)
    for a in range(2 * order + 1):
        for profile in profiles(2 * order - a):
            degree = a + sum(j * count for j, count in profile)
            assert degree % 2 == 0
            coefficient = (-h) ** a / sp.factorial(a)
            coefficient *= gaussian_even_moment(degree) / t2 ** (degree // 2)
            for j, count in profile:
                coefficient *= touchard[j] ** count / (
                    sp.factorial(count) * sp.factorial(j) ** count
                )
            result += coefficient
    return sp.factor(result)


def exact_bell_triangle(maximum: int) -> list[int]:
    """Exact integer recurrence: next row starts at the previous row's end."""
    row = [1]
    bells = [1]
    for _ in range(maximum):
        new_row = [row[-1]]
        for entry in row:
            new_row.append(new_row[-1] + entry)
        row = new_row
        bells.append(row[0])
    return bells


def check_binomial_bell_recurrence(bells: list[int], indices: list[int]) -> None:
    """Independent exact check B_n = sum_{k<n} binom(n-1,k) B_k."""
    for n in indices:
        assert bells[n] == sum(
            math.comb(n - 1, k) * bells[k] for k in range(n)
        ), f"Bell recurrence failed at n={n}"


def hermite_numeric(degree: int, x: mp.mpf) -> mp.mpf:
    if degree == 0:
        return mp.mpf(1)
    previous, current = mp.mpf(1), x
    for j in range(1, degree):
        previous, current = current, x * current - j * previous
    return current


def touchard_numeric(j: int, r: mp.mpf) -> mp.mpf:
    return mp.fsum(
        mp.mpf(int(stirling(j, k, kind=2))) * r**k
        for k in range(j + 1)
    )


def edgeworth_numeric(weight: int, x: mp.mpf, r: mp.mpf) -> mp.mpf:
    t2 = r * (r + 1)
    alpha = {
        j: touchard_numeric(j, r) / t2 ** (mp.mpf(j) / 2)
        for j in range(3, weight + 3)
    }
    terms = []
    for profile in profiles(weight):
        degree = sum(j * count for j, count in profile)
        coefficient = mp.mpf(1)
        for j, count in profile:
            coefficient *= alpha[j] ** count / (
                math.factorial(count) * math.factorial(j) ** count
            )
        terms.append(coefficient * hermite_numeric(degree, x))
    return mp.fsum(terms)


def number_string(value: mp.mpf) -> str:
    return mp.nstr(value, 22)


def symbolic_checks() -> tuple[dict[str, object], sp.Expr, sp.Expr]:
    r, h, x = sp.symbols("r h x", positive=True)
    alpha = {j: sp.Symbol(f"alpha{j}") for j in range(3, 7)}
    e = {w: edgeworth_symbolic(w, x, alpha) for w in range(5)}

    # Verify the finite rule against its independent raising-operator recursion.
    for w in range(1, 5):
        rhs = sp.Integer(0)
        for j in range(3, w + 3):
            term = e[w - j + 2]
            for _ in range(j):
                term = sp.expand(x * term - sp.diff(term, x))
            rhs += (j - 2) * alpha[j] * term / sp.factorial(j)
        assert sp.expand(w * e[w] - rhs) == 0
        assert sp.expand(e[w].subs(x, -x) - (-1) ** w * e[w]) == 0
        assert sp.Poly(e[w], x).degree() <= 3 * w

    t = {j: touchard_polynomial(j, r) for j in range(2, 7)}
    c1 = rational_correction(1, h, r)
    c2 = rational_correction(2, h, r)
    expected_c1 = (
        t[4] / (8 * t[2] ** 2)
        - 5 * t[3] ** 2 / (24 * t[2] ** 3)
        - h * t[3] / (2 * t[2] ** 2)
        - h**2 / (2 * t[2])
    )
    expected_c20 = (
        -t[6] / (48 * t[2] ** 3)
        + 7 * t[3] * t[5] / (48 * t[2] ** 4)
        + 35 * t[4] ** 2 / (384 * t[2] ** 4)
        - 35 * t[3] ** 2 * t[4] / (64 * t[2] ** 5)
        + 385 * t[3] ** 4 / (1152 * t[2] ** 6)
    )
    expected_c2 = (
        expected_c20
        + h * (
            t[5] / (8 * t[2] ** 3)
            - 35 * t[3] * t[4] / (48 * t[2] ** 4)
            + 35 * t[3] ** 3 / (48 * t[2] ** 5)
        )
        + h**2 * (
            -5 * t[4] / (16 * t[2] ** 3)
            + 35 * t[3] ** 2 / (48 * t[2] ** 4)
        )
        + 5 * h**3 * t[3] / (12 * t[2] ** 3)
        + h**4 / (8 * t[2] ** 2)
    )
    assert sp.cancel(c1 - expected_c1) == 0
    assert sp.cancel(c2 - expected_c2) == 0

    expected_c10_expanded = -(
        2 * r**4 + 9 * r**3 + 16 * r**2 + 6 * r + 2
    ) / (24 * r * (r + 1) ** 3)
    expected_c20_expanded = (
        4 * r**8 - 12 * r**7 - 143 * r**6 - 384 * r**5
        - 588 * r**4 - 636 * r**3 + 100 * r**2 + 24 * r + 4
    ) / (1152 * r**2 * (r + 1) ** 6)
    assert sp.cancel(c1.subs(h, 0) - expected_c10_expanded) == 0
    assert sp.cancel(c2.subs(h, 0) - expected_c20_expanded) == 0

    # Check that the zero-shift Hermite coefficients match the rational rule.
    substitutions = {
        alpha[j]: t[j] / t[2] ** sp.Rational(j, 2)
        for j in range(3, 7)
    }
    for q in (1, 2):
        hermite_value = e[2 * q].subs(x, 0).subs(substitutions)
        expected = (c1 if q == 1 else c2).subs(h, 0)
        assert sp.simplify(hermite_value - expected) == 0

    # Independent algebra checks for the two consecutive-ratio coefficients.
    d1 = sp.factor(c1.subs(h, 1) - c1.subs(h, 0))
    d2 = sp.factor(
        c2.subs(h, 1) - c2.subs(h, 0) - c1.subs(h, 0) * d1
    )
    ratio_correction1 = r / (2 * (r + 1) ** 2)
    ratio_correction2 = (
        r**2 * (2 * r**3 + 8 * r**2 + 11 * r + 20)
        / (24 * (r + 1) ** 5)
    )
    assert sp.cancel(1 / r + d1 - ratio_correction1) == 0
    assert sp.cancel(d1 + r * d2 - ratio_correction2) == 0

    return {
        "status": "all exact symbolic assertions passed",
        "hermite_orders_checked": list(range(5)),
        "rational_orders_checked": [1, 2],
        "checks": [
            "finite multiindex rule versus raising-operator recurrence",
            "Hermite parity and degree",
            "general shifted C1 and C2 against compact formulas",
            "expanded rational zero-shift C1 and C2",
            "zero-shift Hermite versus rational coefficients",
            "two consecutive-ratio coefficient simplifications",
        ],
        "C1_h_r": str(c1),
        "C2_zero_r": str(sp.factor(c2.subs(h, 0))),
    }, c1, c2


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output", type=Path,
        default=Path(__file__).resolve().with_name("bell_checks.json"),
    )
    args = parser.parse_args()
    mp.mp.dps = 80

    exact_checks, c1, c2 = symbolic_checks()
    # The symbols are named r and h; fetch them by name without ordering assumptions.
    symbols = {str(symbol): symbol for symbol in c1.free_symbols}
    c1_numeric = sp.lambdify((symbols["r"], symbols["h"]), c1, "mpmath")
    c2_numeric = sp.lambdify((symbols["r"], symbols["h"]), c2, "mpmath")

    main_indices = [50, 100, 250, 500, 1000, 2000]
    central_cases: list[tuple[int, int]] = []
    for n in (100, 500, 2000):
        r = mp.lambertw(n)
        standard_deviation = mp.sqrt(n * (1 + r))
        for target_x in (-2, -1, 0, 1, 2):
            h = int(mp.nint(target_x * standard_deviation))
            central_cases.append((n, h))
    maximum = max(
        max(main_indices) + 1,
        max(n + h for n, h in central_cases),
    )
    bells = exact_bell_triangle(maximum)
    recurrence_indices = list(range(1, 26)) + main_indices
    check_binomial_bell_recurrence(bells, recurrence_indices)

    zero_shift_table: list[dict[str, object]] = []
    ratio_curvature_table: list[dict[str, object]] = []
    for n in main_indices:
        r = mp.lambertw(n)
        lam = mp.exp(r)
        variance = n * (1 + r)
        log_kn = (
            mp.loggamma(n + 1) + lam - 1 - n * mp.log(r)
            - mp.log(2 * mp.pi * variance) / 2
        )
        normalized_exact = mp.exp(mp.log(mp.mpf(bells[n])) - log_kn)
        correction1 = c1_numeric(r, 0) / lam
        correction2 = c2_numeric(r, 0) / lam**2
        error2 = normalized_exact - 1 - correction1 - correction2
        zero_shift_table.append({
            "n": n,
            "r": number_string(r),
            "lambda": number_string(lam),
            "Bn_over_Kn": number_string(normalized_exact),
            "error_leading": number_string(normalized_exact - 1),
            "error_after_C1": number_string(normalized_exact - 1 - correction1),
            "error_after_C2": number_string(error2),
            "error_after_C2_times_lambda_cubed": number_string(error2 * lam**3),
        })

        exact_ratio = mp.mpf(bells[n + 1]) / bells[n]
        ratio_approx1 = n / r + r / (2 * (r + 1) ** 2)
        ratio_approx2 = ratio_approx1 + (
            r**2 * (2 * r**3 + 8 * r**2 + 11 * r + 20)
            / (24 * n * (r + 1) ** 5)
        )
        exact_curvature = (
            mp.mpf(bells[n - 1]) * bells[n + 1] / mp.mpf(bells[n]) ** 2
        )
        curvature_approx = 1 + r / (n * (r + 1))
        ratio_curvature_table.append({
            "n": n,
            "exact_consecutive_ratio": number_string(exact_ratio),
            "ratio_error_after_first_correction": number_string(
                exact_ratio - ratio_approx1
            ),
            "ratio_error_after_second_correction": number_string(
                exact_ratio - ratio_approx2
            ),
            "ratio_second_error_times_n_squared_over_r_squared": number_string(
                (exact_ratio - ratio_approx2) * n**2 / r**2
            ),
            "exact_curvature": number_string(exact_curvature),
            "curvature_error": number_string(exact_curvature - curvature_approx),
            "curvature_error_times_n_squared_over_r_squared": number_string(
                (exact_curvature - curvature_approx) * n**2 / r**2
            ),
        })

    central_table: list[dict[str, object]] = []
    for n, h in central_cases:
        m = n + h
        r = mp.lambertw(n)
        lam = mp.exp(r)
        variance = n * (1 + r)
        x = h / mp.sqrt(variance)
        log_normalized_mass = (
            mp.log(2 * mp.pi * variance) / 2
            + 1 - lam + m * mp.log(r)
            + mp.log(mp.mpf(bells[m])) - mp.loggamma(m + 1)
        )
        normalized_mass = mp.exp(log_normalized_mass)
        coefficients = [
            lam ** (-mp.mpf(w) / 2) * edgeworth_numeric(w, x, r)
            for w in range(5)
        ]
        errors = {}
        for order in (0, 2, 4):
            approximation = mp.exp(-x**2 / 2) * mp.fsum(
                coefficients[:order + 1]
            )
            errors[f"error_order_{order}"] = number_string(
                normalized_mass - approximation
            )
        error4 = normalized_mass - mp.exp(-x**2 / 2) * mp.fsum(coefficients)
        central_table.append({
            "n": n, "h": h, "m": m,
            "x": number_string(x),
            "sqrt_2piA_times_p_m": number_string(normalized_mass),
            **errors,
            "order4_error_times_lambda_5_over_2": number_string(
                error4 * lam ** mp.mpf("2.5")
            ),
        })

    output = {
        "description": "Verification of finite Bell-expansion coefficient rules",
        "precision_decimal_digits": mp.mp.dps,
        "dependencies": {
            "mpmath": mp.__version__,
            "sympy": sp.__version__,
        },
        "scope": (
            "Exact symbolic identities and exact Bell recurrences are checked. "
            "Numerical tables illustrate the analytically proved expansions; "
            "finite numerical data do not prove asymptotic error bounds."
        ),
        "symbolic_checks": exact_checks,
        "exact_bell_recurrence": {
            "generation": "Bell triangle, using only integer addition",
            "generated_through": maximum,
            "independent_binomial_recurrence_checked_at": recurrence_indices,
            "status": "all assertions passed",
        },
        "zero_shift_table": zero_shift_table,
        "ratio_and_curvature_table": ratio_curvature_table,
        "central_shift_table": central_table,
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")
    print(f"Exact symbolic checks passed; Bell numbers generated through {maximum}.")
    print(
        f"Wrote {len(zero_shift_table)} zero-shift rows, "
        f"{len(ratio_curvature_table)} ratio/curvature rows, and "
        f"{len(central_table)} central-shift rows to {args.output.name}."
    )


if __name__ == "__main__":
    main()

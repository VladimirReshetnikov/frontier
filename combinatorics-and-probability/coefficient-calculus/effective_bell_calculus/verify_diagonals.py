#!/usr/bin/env python3
"""Reproduce exact finite checks for the diagonal and cubic formulas.

Requires Python 3 and SymPy. Run:
    python verify_diagonals.py

The resulting diagonal_verification.json records exact symbolic identities,
not numerical approximations. These checks complement the proofs; they do
not replace the arguments for arbitrary indices or any asymptotic theorem.
"""

import argparse
import json
from pathlib import Path
import platform
import sympy as sp


def run_checks(max_defect=5):
    x, z, t = sp.symbols("x z t")
    a, b, lam = sp.symbols("a b lam")
    counts = {}

    def checked(name, expression):
        if sp.cancel(sp.expand(expression)) != 0:
            raise AssertionError(f"Failed exact identity: {name}: {expression}")
        counts[name] = counts.get(name, 0) + 1

    # The triangular recurrence computes the matrix independently of the
    # differential recurrence for its diagonal numerators.
    triangular = {(0, 0): sp.Integer(1)}
    max_n = 2 * max_defect + 2
    for n in range(max_n):
        for k in range(n + 2):
            triangular[n + 1, k] = sp.expand(
                triangular.get((n, k - 1), 0)
                + (a * n + b * k) * triangular.get((n, k), 0)
            )
    numerators = {1: a + b}
    for r in range(2, max_defect + 1):
        previous = numerators[r - 1]
        numerators[r] = sp.expand(
            (a * r + b + (a + 2 * b) * (r - 1) * z) * previous
            + (a + b) * z * (1 - z) * sp.diff(previous, z)
        )

    for r, polynomial in numerators.items():
        checked(
            "parameter_swap_and_coefficient_reversal",
            polynomial
            - z ** (r - 1)
            * polynomial.subs({a: b, b: a, z: 1 / z}, simultaneous=True),
        )
        for n in range(r + 1, 2 * r + 3):
            coefficient = sum(
                polynomial.coeff(z, k) * sp.binomial(n + r - k - 1, 2 * r)
                for k in range(r)
                if n - r - 1 - k >= 0
            )
            checked(
                "matrix_diagonal_vs_rational_numerator",
                coefficient - triangular[n, n - r],
            )
        narayana = sum(
            sp.Rational(1, r)
            * sp.binomial(r, k)
            * sp.binomial(r, k + 1)
            * z**k
            for k in range(r)
        )
        checked(
            "lah_narayana_normalization",
            polynomial.subs({a: 1, b: 1}) - sp.factorial(r + 1) * narayana,
        )
        normalized_parameter = sp.expand(polynomial.subs({a: lam, b: 1 - lam}))
        mass = normalized_parameter.subs(z, 1)
        mean = sp.cancel(sp.diff(normalized_parameter, z).subs(z, 1) / mass)
        variance = sp.cancel(
            (sp.diff(normalized_parameter, z, 2) + sp.diff(normalized_parameter, z))
            .subs(z, 1)
            / mass
            - mean**2
        )
        checked("exact_mean", mean - (r - 1) * (2 - lam) / 3)
        checked(
            "exact_variance",
            variance - (2 - lam) * (1 + lam) * (r * r - 1) / (9 * (2 * r - 1)),
        )

    # A deliberately nonspecial delta series checks the general reciprocity.
    f = t + 2 * t**2 + 3 * t**3 + 5 * t**4 + 7 * t**5 + 11 * t**6
    inverse = t

    def compose_truncated(outer, inner, degree):
        composed = sp.expand(
            sum(c * inner**j for (j,), c in sp.Poly(outer, t).terms())
        )
        return sum(composed.coeff(t, j) * t**j for j in range(degree + 1))

    for n in range(2, max_defect + 2):
        residual = compose_truncated(f, inverse, n).coeff(t, n)
        inverse = sp.expand(inverse - residual * t**n)
    checked(
        "direct_inverse_composition",
        compose_truncated(f, inverse, max_defect + 1) - t,
    )
    checked(
        "reverse_inverse_composition",
        compose_truncated(inverse, f, max_defect + 1) - t,
    )

    def cores_and_numerator(series, r):
        unit = sp.expand(series / t - 1)
        cores = {
            j: sp.factorial(r + j)
            / sp.factorial(j)
            * sp.expand(unit**j).coeff(t, r)
            for j in range(1, r + 1)
        }
        numerator = sp.expand(
            sum(cores[j] * z ** (j - 1) * (1 - z) ** (r - j) for j in cores)
        )
        return cores, numerator

    for r in range(1, max_defect + 1):
        cores, direct = cores_and_numerator(f, r)
        _, reverted = cores_and_numerator(inverse, r)
        checked(
            "general_inverse_numerator_reversal",
            reverted - (-1) ** r * z ** (r - 1) * direct.subs(z, 1 / z),
        )
        polynomial = sp.expand(
            sum(
                cores[j]
                / sp.factorial(r + j)
                * sp.prod(x - k for k in range(r + j))
                for j in cores
            )
        )
        leading = sp.Rational(2) ** r / sp.factorial(r)
        checked("leading_diagonal_coefficient", polynomial.coeff(x, 2 * r) - leading)
        correction = r * (r - 1) * sp.Rational(3, 4) - r * (2 * r - 1)
        checked(
            "next_diagonal_coefficient",
            polynomial.coeff(x, 2 * r - 1) - leading * correction,
        )

    # Independent symbolic expansion of the small-saddle equation and action.
    beta, gamma, eps = sp.symbols("beta gamma eps")
    saddle = eps - 2 * beta * eps**2 + (8 * beta**2 - 3 * gamma) * eps**3
    saddle_residual = sp.series(
        saddle + 2 * beta * saddle**2 + 3 * gamma * saddle**3 - eps,
        eps,
        0,
        4,
    ).removeO()
    checked("cubic_saddle_reversion", saddle_residual)
    action_correction = sp.series(
        saddle
        + beta * saddle**2
        + gamma * saddle**3
        - eps * sp.log(saddle / eps)
        - eps,
        eps,
        0,
        4,
    ).removeO()
    checked(
        "cubic_saddle_action",
        action_correction - beta * eps**2 - (gamma - 2 * beta**2) * eps**3,
    )
    b2, b3 = sp.symbols("b2 b3")
    converted = (-sp.Rational(2, 3) + beta + gamma - 2 * beta**2).subs(
        {beta: b2 - sp.Rational(1, 2), gamma: b3 - b2 + sp.Rational(1, 3)}
    )
    checked(
        "cubic_coefficient_conversion",
        converted - (b3 - 2 * b2**2 + 2 * b2 - sp.Rational(4, 3)),
    )
    examples = {
        "set_partitions": (sp.Rational(2, 3), sp.Rational(1, 3), -sp.Rational(4, 3), -sp.Rational(5, 9)),
        "permutation_cycles": (sp.Rational(4, 3), sp.Integer(2), -sp.Rational(2, 3), -sp.Rational(2, 9)),
        "ordered_blocks": (sp.Integer(1), sp.Integer(1), -sp.Integer(1), -sp.Rational(1, 3)),
    }
    for name, (v2, v3, c2, c3) in examples.items():
        checked("classical_cubic_parameters", v2 - 2 - c2)
        checked(
            "classical_cubic_parameters",
            v3 - 2 * v2**2 + 2 * v2 - sp.Rational(4, 3) - c3,
        )

    return {
        "schema_version": 1,
        "status": "all_passed",
        "arithmetic": "exact integer and rational polynomial arithmetic",
        "maximum_symbolic_defect": max_defect,
        "number_of_exact_identities_checked": sum(counts.values()),
        "checks": counts,
        "general_series": str(f),
        "inverse_through_checked_order": str(inverse),
        "software": {"python": platform.python_version(), "sympy": sp.__version__},
        "scope": "Finite exact checks; asymptotic estimates and all-index claims are proved in the paper.",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-defect", type=int, default=5)
    parser.add_argument(
        "--output", type=Path, default=Path(__file__).with_name("diagonal_verification.json")
    )
    args = parser.parse_args()
    if not 1 <= args.max_defect <= 8:
        parser.error("--max-defect must be between 1 and 8")
    result = run_checks(args.max_defect)
    args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()

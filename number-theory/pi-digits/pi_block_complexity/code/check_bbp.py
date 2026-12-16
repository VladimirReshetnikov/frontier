#!/usr/bin/env python3
"""Exact checks for the rational corrections of the BBP tail.

Dependencies: Python 3 and SymPy.  No network access is used.

The algebraic checks use exact integers and rational functions.  The finite
tail checks use an exact rational enclosure of pi from Machin's formula and
the alternating-series bound for arctan.  Floating-point numbers appear only
in descriptive output, never in a pass/fail decision.

These checks do not formalize the classical BBP or Machin identities, nor do
finite checks prove the general analytic remainder theorem.  The polynomial
remainder certificate does not assume convergence of an infinite Taylor
series on [0, 1].
"""

from __future__ import annotations

import argparse
import json
from fractions import Fraction
from math import factorial
from pathlib import Path

import sympy as sp


def as_fraction(value: sp.Expr) -> Fraction:
    value = sp.cancel(value)
    numerator, denominator = value.as_numer_denom()
    if not numerator.is_Integer or not denominator.is_Integer:
        raise ValueError(f"Expected a rational constant, got {value}")
    return Fraction(int(numerator), int(denominator))


def arctan_interval(reciprocal: int, terms: int) -> tuple[Fraction, Fraction]:
    """Enclose arctan(1/reciprocal) by consecutive alternating sums."""
    partial = sum(
        (Fraction((-1) ** k, (2 * k + 1) * reciprocal ** (2 * k + 1))
         for k in range(terms)),
        Fraction(0),
    )
    next_term = Fraction(
        (-1) ** terms, (2 * terms + 1) * reciprocal ** (2 * terms + 1)
    )
    neighbor = partial + next_term
    return min(partial, neighbor), max(partial, neighbor)


def machin_pi_interval(terms: int = 90) -> tuple[Fraction, Fraction]:
    low5, high5 = arctan_interval(5, terms)
    low239, high239 = arctan_interval(239, terms)
    return 16 * low5 - 4 * high239, 16 * high5 - 4 * low239


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output-directory", type=Path, default=Path(__file__).resolve().parent.parent / "checks"
    )
    args = parser.parse_args()
    args.output_directory.mkdir(parents=True, exist_ok=True)

    n = sp.symbols("n", integer=True, nonnegative=True)
    t, u = sp.symbols("t u")
    R = 4 / (8*n + 1) - 2 / (8*n + 4) - 1 / (8*n + 5) - 1 / (8*n + 6)
    P = 4 - 2*t**3 - t**4 - t**5
    Q = (t**2 + 2) * (t**2 + 2*t + 2)
    D = 1 + 2*u + 2*u**3 - u**4

    checks: list[str] = []

    def check(condition: bool, name: str) -> None:
        if not condition:
            raise AssertionError(name)
        checks.append(name)

    check(sp.expand(P - (1-t)*Q) == 0, "BBP numerator factorization")
    check(
        sp.expand(16-t**8 - (2-t**2)*Q*(t**2-2*t+2)) == 0,
        "geometric-tail denominator factorization",
    )
    check(
        sp.cancel(Q/(16-t**8) - 1/((2-t**2)*(t**2-2*t+2))) == 0,
        "exact cancellation in the BBP tail integral",
    )
    check(
        sp.expand(((2-t**2)*(t**2-2*t+2)).subs(t, 1-u) - D) == 0,
        "u = 1-t denominator identity",
    )
    check(
        sp.expand(D-1-(2*u+u**3*(2-u))) == 0,
        "positivity certificate D-1 = 2u + u^3(2-u)",
    )
    check(
        sp.factor(R) == (120*n**2+151*n+47)/
        ((2*n+1)*(4*n+3)*(8*n+1)*(8*n+5)),
        "BBP rational function factorization",
    )

    # Check the termwise integration identity exactly for a range of n.
    # The general formula follows from the elementary integral of a monomial.
    for nv in range(13):
        integral = sp.integrate(t**(8*nv)*P, (t, 0, 1))
        check(integral == R.subs(n, nv), f"termwise integral at n={nv}")

    a: list[int] = []
    for k in range(11):
        a.append(
            1 if k == 0 else
            -2*a[k-1] - (2*a[k-3] if k >= 3 else 0)
            + (a[k-4] if k >= 4 else 0)
        )
    check(
        a == [1, -2, 4, -10, 25, -60, 144, -348, 841, -2030, 4900],
        "integer recurrence coefficients through k=10",
    )

    pi_low, pi_high = machin_pi_interval()
    check(Fraction(3) < pi_low < pi_high < Fraction(22, 7),
          "Machin enclosure is ordered and in a basic pi interval")

    small_n = [0, 1, 2, 3, 8, 16, 32]
    exact_tails: dict[int, tuple[Fraction, Fraction]] = {}
    for nv in small_n:
        partial = sum(
            (Fraction(16**(nv-k)) * as_fraction(R.subs(n, k))
             for k in range(nv+1)),
            Fraction(0),
        )
        low = 16**nv*pi_low-partial
        high = 16**nv*pi_high-partial
        bound = Fraction(1, (8*nv+9)*(8*nv+10))
        check(Fraction(0) < low < high < bound,
              f"positive BBP-tail enclosure and sharp elementary upper bound n={nv}")
        exact_tails[nv] = (low, high)

    order_records = []
    correction_functions = []
    for L in range(7):
        polynomial = sum((a[k]*u**k for k in range(L)), sp.Integer(0))
        B = sp.cancel((1-D*polynomial)/u**L)
        check(B.is_polynomial(u), f"polynomial remainder B_{L}")
        check(sp.Poly(B, u).degree() <= 3, f"remainder degree at L={L}")
        check(sp.expand(D*polynomial+u**L*B-1) == 0,
              f"exact finite remainder identity at L={L}")
        K = sum(abs(c) for c in sp.Poly(B, u).all_coeffs())
        C = sp.Rational(K*factorial(L+1), 8**(L+2))
        A = sum(
            (a[k]*sp.factorial(k+1)/sp.rf(8*n+9, k+2) for k in range(L)),
            sp.Integer(0),
        )
        correction_functions.append(A)

        # Expand the integral of (1-t)^(L+1) and compare rational functions.
        beta_expansion = sum(
            (-1)**j*sp.binomial(L+1, j)/(8*n+9+j)
            for j in range(L+2)
        )
        beta_closed = sp.factorial(L+1)/sp.rf(8*n+9, L+2)
        check(sp.cancel(beta_expansion-beta_closed) == 0,
              f"exact beta integral rational identity at L={L}")

        new_R = sp.cancel(R+A-16*A.subs(n, n-1))
        numerator, denominator = new_R.as_numer_denom()
        decay_order = sp.degree(denominator, n)-sp.degree(numerator, n)
        check(decay_order >= L+2, f"corrected forcing decay order at L={L}")
        leading_coefficient = sp.limit(new_R*n**(L+2), n, sp.oo)
        rational_shift = 16*A.subs(n, -1)
        check(rational_shift.is_Rational,
              f"finite rational initial correction at L={L}")

        tail_records = []
        for nv in small_n:
            low, high = exact_tails[nv]
            av = as_fraction(A.subs(n, nv))
            bound = as_fraction(K*beta_closed.subs(n, nv))
            coarse_bound = as_fraction(C)/Fraction((nv+1)**(L+2))
            check(bound <= coarse_bound,
                  f"exact-to-power remainder comparison L={L}, n={nv}")
            error_low, error_high = low-av, high-av
            check(-bound <= error_low <= error_high <= bound,
                  f"rigorous rational tail check L={L}, n={nv}")
            ratio = max(abs(error_low), abs(error_high))/bound
            tail_records.append({
                "n": nv,
                "enclosure_inside_proved_bound": True,
                "ratio_upper_bound_display_only": float(ratio),
            })

        # Verify the finite telescoping identity, including the initial term.
        for N in range(7):
            old_partial = sum(
                (R.subs(n, k)/sp.Integer(16)**k for k in range(N+1)),
                sp.Integer(0),
            )
            new_partial = sum(
                (new_R.subs(n, k)/sp.Integer(16)**k for k in range(N+1)),
                sp.Integer(0),
            )
            boundary = -16*A.subs(n, -1)+A.subs(n, N)/sp.Integer(16)**N
            check(sp.cancel(new_partial-old_partial-boundary) == 0,
                  f"finite telescoping including initial term L={L}, N={N}")

        # Verify the recurrence for the corrected unwrapped partial sums.
        for nv in range(7):
            s0 = sum(
                (sp.Integer(16)**(nv-k)*R.subs(n, k) for k in range(nv+1)),
                sp.Integer(0),
            )
            s1 = sum(
                (sp.Integer(16)**(nv+1-k)*R.subs(n, k) for k in range(nv+2)),
                sp.Integer(0),
            )
            z0 = s0+A.subs(n, nv)
            z1 = s1+A.subs(n, nv+1)
            forcing = R.subs(n, nv+1)+A.subs(n, nv+1)-16*A.subs(n, nv)
            check(sp.cancel(z1-16*z0-forcing) == 0,
                  f"corrected orbit recurrence L={L}, n={nv}")

        order_records.append({
            "L": L,
            "remainder_polynomial_B_L": str(sp.expand(B)),
            "K_L": str(K),
            "C_L": str(C),
            "A_L": str(A),
            "forcing_decay_order": int(decay_order),
            "forcing_leading_coefficient": str(leading_coefficient),
            "rational_shift_16_A_L_minus1": str(rational_shift),
            "tail_checks": tail_records,
        })

    # This separate purely formal finite-sum check avoids relying on the
    # particular correction formulas for the telescoping cancellation.
    formal_values = {k: sp.Symbol(f"a_{k}") for k in range(-1, 8)}
    formal_sum = sum(
        (formal_values[k]-16*formal_values[k-1])/sp.Integer(16)**k
        for k in range(8)
    )
    check(
        sp.expand(formal_sum-(formal_values[7]/sp.Integer(16)**7
                              -16*formal_values[-1])) == 0,
        "formal telescoping with independent correction values",
    )

    report = {
        "status": "PASS",
        "check_count": len(checks),
        "sympy_version": sp.__version__,
        "arithmetic": "exact integers and rational functions; exact Fraction enclosures",
        "pi_enclosure_method": "Machin identity with 90-term alternating arctan bounds",
        "pi_enclosure_width_display_only": f"{float(pi_high-pi_low):.6e}",
        "coefficients_a_0_through_a_10": a,
        "orders": order_records,
        "initial_term_convention": {
            "corrected_orbit_initial_value_before_mod_one": "R(0)+A_L(0)",
            "new_rational_forcing_initial_value": "R(0)+A_L(0)-16*A_L(-1)",
            "finite_sum_identity":
                "sum_{n=0}^N 16^-n R_L(n) = sum_{n=0}^N 16^-n R(n)"
                " - 16*A_L(-1) + 16^-N*A_L(N)",
            "infinite_sum_identity_given_BBP":
                "sum_{n=0}^infinity 16^-n R_L(n) = pi - 16*A_L(-1)",
        },
        "limitations": [
            "The classical BBP and Machin identities are mathematical inputs.",
            "Finite tests supplement the general analytic proof, not replace it.",
            "No conclusion about cancellation, digit frequencies, or normality follows from these checks.",
            "The proof uses finite polynomial remainders, not infinite Taylor convergence on [0,1].",
        ],
        "checks": checks,
    }
    json_path = args.output_directory/"check_bbp.json"
    text_path = args.output_directory/"check_bbp.txt"
    json_path.write_text(json.dumps(report, indent=2)+"\n", encoding="utf-8")

    lines = [
        "BBP rational tail correction verification",
        f"Status: PASS ({len(checks)} exact checks)",
        f"SymPy: {sp.__version__}",
        "Pass/fail decisions use exact arithmetic throughout.",
        "Machin enclosure: 90 terms in each alternating arctan series.",
        f"Enclosure width (display only): {float(pi_high-pi_low):.6e}",
        "",
        "L | K_L | C_L | forcing decay | forcing leading coefficient | 16 A_L(-1)",
    ]
    for record in order_records:
        lines.append(
            f"{record['L']} | {record['K_L']} | {record['C_L']} | "
            f"n^-{record['forcing_decay_order']} | "
            f"{record['forcing_leading_coefficient']} | "
            f"{record['rational_shift_16_A_L_minus1']}"
        )
    lines += [
        "",
        "Tail comparisons were checked at n = 0, 1, 2, 3, 8, 16, 32.",
        "Each L = 0,...,6 has exact finite remainder and beta-integral certificates.",
        "Finite telescoping and orbit recurrence were checked for indices 0,...,6.",
        "",
        "Initial term:",
        "  Corrected orbit starts at R(0)+A_L(0), before reduction modulo one.",
        "  Rational forcing R_L(0) equals R(0)+A_L(0)-16*A_L(-1).",
        "  Its infinite series therefore sums to pi-16*A_L(-1).",
        "",
        "Limitations:",
    ] + [f"  - {item}" for item in report["limitations"]]
    text_path.write_text("\n".join(lines)+"\n", encoding="utf-8")
    print("\n".join(lines))
    print(f"\nDetailed output: {json_path}")
    print(f"Text output: {text_path}")


if __name__ == "__main__":
    main()

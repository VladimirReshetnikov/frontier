#!/usr/bin/env python3
"""Exact checks for the localized perturbation in tauberian_sharpness.tex.

The finite-smoothness polynomial bump used here is a fully explicit
alternative to the C-infinity bump used in the theorem.  This script checks
algebraic identities.  It is not a substitute for the analytic proof.
Requires Python 3.9+ and only the standard library. Run without -O.
"""
from fractions import Fraction as F
from math import comb
from pathlib import Path
import json


def derivative(p, order=1):
    p = list(p)
    for _ in range(order):
        p = [F(i) * p[i] for i in range(1, len(p))]
    return p


def evaluate(p, x):
    x = F(x)
    value = F(0)
    for coefficient in reversed(p):
        value = value * x + coefficient
    return value


def integrate(p, left, right):
    return sum((c * (F(right) ** (i + 1) - F(left) ** (i + 1)) / (i + 1)
                for i, c in enumerate(p)), F(0))


def times_power(p, k):
    return [F(0)] * k + list(p)


def main():
    # psi(z)=(1-z^2)^8 on [-1,1], extended by zero.
    psi = [F(0)] * 17
    for k in range(9):
        psi[2 * k] = F((-1) ** k * comb(8, k))
    phi = [-x for x in derivative(psi, 5)]

    # psi vanishes to order eight at both endpoints.  Thus phi, phi', phi''
    # paste continuously to zero; phi has more than the regularity needed.
    for endpoint in [-1, 1]:
        for order in range(8):
            assert evaluate(derivative(psi, order), endpoint) == 0

    moments = [integrate(times_power(phi, j), -1, 1) for j in range(5)]
    assert moments == [0] * 5
    partial = [F(comb(4, j)) * integrate(times_power(phi, j), -1, 0)
               for j in range(5)]
    assert partial[0] == -derivative(psi, 4)[0] == -672
    assert partial[0] != 0

    # Full weighted pulse mass vanishes as a polynomial in epsilon:
    # integral (1+epsilon*z)^4 phi(z) dz = 0.
    full_mass_coefficients = [F(comb(4, j)) * moments[j] for j in range(5)]
    assert full_mass_coefficients == [0] * 5

    variation_bound = sum(abs(x) for x in partial[1:])
    eps_safe = min(F(1, 4), abs(partial[0]) / (2 * variation_bound))
    assert eps_safe > 0
    # For 0 <= epsilon <= eps_safe <= 1,
    # |J(epsilon)-J(0)| <= epsilon * sum_{j>=1}|J_j| <= |J(0)|/2.
    assert eps_safe * variation_bound <= abs(partial[0]) / 2

    rows = []
    for denominator in [8, 16, 32, 64, 128, 256, 512, 1024]:
        eps = F(1, denominator)
        partial_value = evaluate(partial, eps)
        rows.append({
            "epsilon": str(eps),
            "partial_mass_divided_by_amplitude_times_epsilon_X": str(partial_value),
            "ratio_to_limit": str(partial_value / partial[0]),
            "within_certified_small_range": eps <= eps_safe,
        })

    coefficient_bound = sum(abs(x) for x in phi)
    # On [-1,1], |phi| <= B.  Thus ||phi||_1 <= 2B; Taylor with five
    # vanishing moments gives |F(v)| <= (2B/120)|v|^5, and hence the
    # simpler universal bound 2B*min(|v|^5,1).
    result = {
        "status": "all exact rational checks passed",
        "scope": "algebraic pulse identities; not a formal verification of the analytic theorem",
        "psi": "(1-z^2)^8 on [-1,1], zero outside",
        "phi": "-fifth derivative of psi",
        "moments_0_through_4": [str(x) for x in moments],
        "weighted_total_mass_polynomial_coefficients": [str(x) for x in full_mass_coefficients],
        "partial_mass_polynomial_coefficients": [str(x) for x in partial],
        "nonzero_partial_limit": str(partial[0]),
        "certified_epsilon_range": "0 < epsilon <= " + str(eps_safe),
        "coefficient_sup_bound_B": str(coefficient_bound),
        "fourier_envelope_constant_2B": str(2 * coefficient_bound),
        "sample_exact_partial_masses": rows,
    }
    out = Path(__file__).with_name("pulse_checks.json")
    out.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()

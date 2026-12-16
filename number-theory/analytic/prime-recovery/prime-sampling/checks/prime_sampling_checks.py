#!/usr/bin/env python3
"""Finite sanity checks for prime_sampling.tex, not proofs of its theorems."""
from __future__ import annotations

import argparse
import json
from fractions import Fraction
from pathlib import Path
import mpmath as mp


def prime_powers(limit: int) -> list[int]:
    """1 and prime powers <= limit, found by an ordinary prime sieve."""
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[:2] = b"\x00\x00"
    for p in range(2, int(limit**0.5) + 1):
        if sieve[p]:
            sieve[p*p:limit+1:p] = b"\x00" * ((limit-p*p)//p+1)
    values = {1}
    for p in range(2, limit + 1):
        if sieve[p]:
            value = p
            while value <= limit:
                values.add(value)
                value *= p
    return sorted(values)


def is_prime_power_by_trial_division(n: int) -> bool:
    """Independent exact membership check, including 1 by convention."""
    if n == 1:
        return True
    p = 2
    while p * p <= n and n % p:
        p += 1
    if p * p > n:
        return True
    while n % p == 0:
        n //= p
    return n == 1


def rational_product(x: Fraction, values: list[int]) -> Fraction:
    result = Fraction(1)
    for n in values:
        result *= 1 - x*x/(n*n)
        if result == 0:
            return result
    return result


def run() -> dict:
    mp.mp.dps = 90
    a, tolerance = mp.pi/2, mp.mpf("1e-70")
    failures, assertions = [], 0

    def check(condition, label, **context):
        nonlocal assertions
        assertions += 1
        if not condition:
            failures.append({"label": label, **context})

    def fmt(x):
        return mp.nstr(x, 25)

    def phi(w, rho):
        return 1 + w + w/mp.log(mp.exp(2)+w)**rho

    def psi(w):
        return 1 + w/mp.log(mp.log(mp.exp(mp.exp(2))+w))

    radii_text = [
        "1e-8", "1e-4", ".1", "1", "10", "100",
        "1e4", "1e8", "1e12", "1e20", "1e40", "1e80",
    ]
    theta_fractions_text = [
        "-.99999999999999999999", "-.99", "-.9", "-.75",
        "-.5", "-.25", "0", ".25", ".5", ".75", ".9", ".99",
        ".99999999999999999999",
    ]
    rhos_text = [".125", ".25", ".5", ".875"]
    phi_count = psi_count = phi_angular_checks = 0
    phi_min_ratios = {}
    for rho_text in rhos_text:
        rho = mp.mpf(rho_text)
        b0 = mp.atan(mp.sqrt(2)/3)
        constant = rho*b0/(3*mp.pi*mp.sqrt(2)*2**rho)
        minimum_ratio = mp.inf
        for radius_text in radii_text:
            radius = mp.mpf(radius_text)
            for theta_text in theta_fractions_text:
                theta = a*mp.mpf(theta_text)
                w = radius*mp.exp(1j*theta)
                value = phi(w, rho)
                phi_count += 1
                context = dict(rho=rho_text, radius=radius_text,
                               theta_over_A=theta_text)
                check(mp.re(value) >= 1-tolerance,
                      "Phi right-half-plane image", **context)
                check(abs(value) <= (1+2*radius)*(1+tolerance),
                      "Phi size bound", **context)
                if radius >= 2*mp.exp(2):
                    gap = a-abs(mp.arg(value))
                    bound = constant/mp.log(3*radius/2)**(rho+1)
                    check(gap >= bound*(1-tolerance),
                          "Phi proved explicit angular bound", **context)
                    phi_angular_checks += 1
                    minimum_ratio = min(minimum_ratio, gap/bound)
        phi_min_ratios[rho_text] = fmt(minimum_ratio)

    for radius_text in radii_text:
        radius = mp.mpf(radius_text)
        for theta_text in theta_fractions_text:
            theta = a*mp.mpf(theta_text)
            w = radius*mp.exp(1j*theta)
            value = psi(w)
            denominator = mp.log(mp.log(mp.exp(mp.exp(2))+w))
            psi_count += 1
            context = dict(radius=radius_text, theta_over_A=theta_text)
            check(mp.re(denominator) >= 2-tolerance,
                  "Psi logarithm branch", **context)
            check(mp.re(value) >= 1-tolerance,
                  "Psi right-half-plane image", **context)
            comparison = a-abs(theta)+abs(mp.arg(denominator))
            check(a-abs(mp.arg(value)) >= comparison-tolerance,
                  "Psi angular improvement after adding one", **context)

    # These are finite illustrations, deliberately not assertions of a limit.
    psi_observations = []
    for exponent in [6, 10, 20, 40, 80]:
        radius = mp.mpf(10)**exponent
        theta = a-radius**mp.mpf("-.5")
        gap = a-abs(mp.arg(psi(radius*mp.exp(1j*theta))))
        psi_observations.append({
            "R": "1e"+str(exponent), "theta": "A-R^(-1/2)",
            "gap_times_logR_loglogR_divided_by_A":
                fmt(gap*mp.log(radius)*mp.log(mp.log(radius))/a),
        })

    def positive_preimage(function, target):
        lower, upper = mp.mpf(0), mp.mpf(target+1)
        while function(upper) < target:
            upper *= 2
        for _ in range(270):
            midpoint = (lower+upper)/2
            if function(midpoint) < target:
                lower = midpoint
            else:
                upper = midpoint
        return (lower+upper)/2

    prime_samples = [2, 3, 5, 101, 1009, 10007]
    inverse_checks = 0
    for rho_text in rhos_text:
        rho, previous_x = mp.mpf(rho_text), mp.mpf(0)
        for p in prime_samples:
            x = positive_preimage(lambda y: phi(y, rho), p)
            check(abs(phi(x, rho)-p) < mp.mpf("1e-65"),
                  "Phi positive preimage", rho=rho_text, prime=p)
            check(x > previous_x, "Phi preimage increasing",
                  rho=rho_text, prime=p)
            previous_x = x
            inverse_checks += 1
    previous_x = mp.mpf(0)
    for p in prime_samples:
        x = positive_preimage(psi, p)
        check(abs(psi(x)-p) < mp.mpf("1e-65"),
              "Psi positive preimage", prime=p)
        check(x > previous_x, "Psi preimage increasing", prime=p)
        previous_x = x
        inverse_checks += 1

    # All these product checks use exact rational arithmetic.
    cutoff, extension_cutoff = 256, 2048
    values = prime_powers(cutoff)
    value_set = set(values)
    for n in range(1, cutoff+1):
        check((n in value_set) == is_prime_power_by_trial_division(n),
              "exact prime-power membership", integer=n)
    for n in values:
        check(rational_product(Fraction(n), values) == 0,
              "exact positive product zero", integer=n)
        check(rational_product(Fraction(-n), values) == 0,
              "exact negative product zero", integer=n)
    nonzero_points = [Fraction(3, 2), Fraction(2, 3), Fraction(6), Fraction(10)]
    for x in nonzero_points:
        px, pmx = rational_product(x, values), rational_product(-x, values)
        check(px != 0, "exact product nonzero", rational=str(x))
        check(px == pmx, "exact product evenness", rational=str(x))

    # The bound applies to every omitted integer, hence every prime power.
    # Its exponent is rational; the proof is in README.md.
    radius_q = Fraction(3, 2)
    exponent_q = radius_q**2/(1-radius_q**2/(cutoff+1)**2)/cutoff
    exponent_mp = mp.mpf(exponent_q.numerator)/exponent_q.denominator
    bound_mp = mp.expm1(exponent_mp)
    tail_values = [n for n in prime_powers(extension_cutoff) if n > cutoff]
    tail_comparisons, max_deviation = 0, mp.mpf(0)
    for multiplier in [mp.mpf(".25"), mp.mpf(".5"), mp.mpf(1)]:
        radius = mp.mpf(3)/2*multiplier
        for j in range(24):
            w = radius*mp.exp(2j*mp.pi*j/24)
            finite_tail = mp.mpc(1)
            for n in tail_values:
                finite_tail *= 1-w*w/(n*n)
            deviation = abs(finite_tail-1)
            max_deviation = max(max_deviation, deviation)
            check(deviation <= bound_mp*(1+tolerance),
                  "finite tail versus proved infinite tail bound",
                  radius_multiplier=fmt(multiplier), angle_index=j)
            tail_comparisons += 1

    return {
        "description": "Finite sanity checks accompanying prime_sampling.tex",
        "limitations": [
            "Numerical checks do not prove the sampling theorems.",
            "Finite angular observations do not establish asymptotic limits.",
            "No numerical inversion of the infinite annihilator is attempted.",
            "Tail-bound exponent is exact rational; proof is in README.md.",
            "Transcendental decimals are approximations, not interval certificates.",
        ],
        "precision_decimal_digits": mp.mp.dps, "mpmath_version": mp.__version__,
        "failures": len(failures), "failure_details": failures,
        "assertions": assertions,
        "maps": {
            "domain": "Re(w)>0; w=R exp(i theta); A=pi/2",
            "radii": radii_text, "theta_over_A": theta_fractions_text,
            "Phi_rho_parameters": rhos_text, "Phi_grid_points": phi_count,
            "Phi_explicit_angular_bound_checks": phi_angular_checks,
            "Phi_angular_bound_constant":
                "rho*atan(sqrt(2)/3)/(3*pi*sqrt(2)*2^rho)",
            "Phi_minimum_gap_to_lower_bound_ratio": phi_min_ratios,
            "Psi_grid_points": psi_count,
            "Psi_angular_observations_only": psi_observations,
            "positive_preimage_checks": inverse_checks,
            "positive_preimage_primes": prime_samples,
        },
        "finite_product": {
            "cutoff_N": cutoff,
            "prime_power_factors_including_one": len(values),
            "exact_zero_locations_checked": 2*len(values),
            "exact_nonzero_and_evenness_points": [str(x) for x in nonzero_points],
            "tail_extension_cutoff_M": extension_cutoff,
            "tail_extension_factor_count": len(tail_values),
            "tail_comparison_points": tail_comparisons,
            "tail_bound_radius_R": str(radius_q),
            "tail_bound_exponent_E_exact": {
                "numerator": str(exponent_q.numerator),
                "denominator": str(exponent_q.denominator),
                "decimal_illustration": fmt(exponent_mp),
            },
            "tail_bound_formula": "E=R^2/[N*(1-R^2/(N+1)^2)]",
            "relative_tail_bound_formula": "|P/P_N-1| <= exp(E)-1",
            "relative_tail_bound_decimal_illustration": fmt(bound_mp),
            "maximum_finite_tail_deviation_decimal": fmt(max_deviation),
        },
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path,
        default=Path(__file__).with_name("prime_sampling_checks.json"))
    args = parser.parse_args()
    result = run()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2)+"\n", encoding="utf-8")
    print(json.dumps({
        "output": str(args.output), "failures": result["failures"],
        "assertions": result["assertions"],
        "Phi_grid_points": result["maps"]["Phi_grid_points"],
        "Psi_grid_points": result["maps"]["Psi_grid_points"],
    }, indent=2))
    raise SystemExit(1 if result["failures"] else 0)


if __name__ == "__main__":
    main()

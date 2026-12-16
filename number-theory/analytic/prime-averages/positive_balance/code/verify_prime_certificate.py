#!/usr/bin/env python3
"""Certify one finite positive prime-error balancing example.

This verifier uses Python's integer arithmetic only for every mathematical
bound. It does not import a floating-point or arbitrary-precision real package.
Its only inputs are the four integer cutoffs and four fixed rational weights
below. It regenerates ../data/prime_certificate.json, rather than trusting
numerical data from the illustration program.

The certificate proves only the three inequalities for this finite example.
It does not prove the asymptotic theorem or any form of RH/GRH.

For each prime p, write p=2^k r, 1<=r<2, and put
z=(r-1)/(r+1)=(p-2^k)/(p+2^k), so 0<=z<1/3. We use

    log r = 2 sum_{n=0}^{M-1} z^(2n+1)/(2n+1) + remainder,
    0 <= remainder <= 9/[4(2M+1)3^(2M+1)].

The same series with z=1/3 bounds log 2. Every multiplication and division
is rounded outward on the integer grid P^(-1) Z. Square roots are enclosed
by integer isqrt, and quotients use all four corners of the operand box.

The rational weights were found separately by an 80-decimal-digit linear
solve, followed by rounding the first three weights to denominator 10^12
and assigning the remaining mass to the fourth. This discovery calculation
is not used or trusted by the verifier.
"""

from __future__ import annotations

import argparse
from bisect import bisect_left
from dataclasses import dataclass
import json
from math import isqrt
from pathlib import Path
from time import perf_counter_ns


DECIMAL_DIGITS = 50
P = 10**DECIMAL_DIGITS
M = 60
Q = 10**12
CUTOFFS = (247428, 249270, 250594, 254609)
WEIGHT_NUMERATORS = (258363580825, 267885239466, 238695334307, 235055845402)
OBSERVABLES = ((3, 1), (3, 2), (4, 1))
TARGET_DENOMINATOR = 10**13


def ceil_div(numerator: int, denominator: int) -> int:
    """Ceiling division, including signed numerators, for positive denominator."""
    if denominator <= 0:
        raise ValueError("denominator must be positive")
    return -((-numerator) // denominator)


@dataclass(frozen=True)
class Interval:
    """Closed interval [lo/P, hi/P], stored as exact integer endpoints."""

    lo: int
    hi: int

    def __post_init__(self) -> None:
        if self.lo > self.hi:
            raise ValueError("reversed interval")

    def add(self, other: Interval) -> Interval:
        return Interval(self.lo + other.lo, self.hi + other.hi)

    def scale_nonnegative_integer(self, factor: int) -> Interval:
        if factor < 0:
            raise ValueError("factor must be nonnegative")
        return Interval(factor * self.lo, factor * self.hi)

    def multiply_nonnegative(self, other: Interval) -> Interval:
        if self.lo < 0 or other.lo < 0:
            raise ValueError("this multiplication requires nonnegative operands")
        return Interval(
            (self.lo * other.lo) // P,
            ceil_div(self.hi * other.hi, P),
        )

    def divide_positive(self, denominator: Interval) -> Interval:
        if denominator.lo <= 0:
            raise ValueError("divisor interval must be strictly positive")
        corners = tuple(
            (P * numerator, divisor)
            for numerator in (self.lo, self.hi)
            for divisor in (denominator.lo, denominator.hi)
        )
        return Interval(
            min(numerator // divisor for numerator, divisor in corners),
            max(ceil_div(numerator, divisor) for numerator, divisor in corners),
        )


def fixed_decimal(value: int) -> str:
    """Exact decimal representation of an integer divided by P; no real arithmetic."""
    sign = "-" if value < 0 else ""
    whole, fractional = divmod(abs(value), P)
    return f"{sign}{whole}.{fractional:0{DECIMAL_DIGITS}d}"


def interval_record(value: Interval) -> dict[str, str]:
    return {
        "lower_scaled_integer": str(value.lo),
        "upper_scaled_integer": str(value.hi),
        "lower_decimal_exact": fixed_decimal(value.lo),
        "upper_decimal_exact": fixed_decimal(value.hi),
    }


def log_ratio_interval(z_numerator: int, z_denominator: int) -> Interval:
    """Bound log((1+z)/(1-z)) for exact rational 0<=z<=1/3."""
    if not (0 <= 3 * z_numerator <= z_denominator):
        raise ValueError("series requires 0 <= z <= 1/3")
    if z_numerator == 0:
        return Interval(0, 0)
    z = Interval(
        (P * z_numerator) // z_denominator,
        ceil_div(P * z_numerator, z_denominator),
    )
    z_squared = z.multiply_nonnegative(z)
    power = z
    lower_sum = 0
    upper_sum = 0
    for n in range(M):
        denominator = 2 * n + 1
        lower_sum += (2 * power.lo) // denominator
        upper_sum += ceil_div(2 * power.hi, denominator)
        if n + 1 < M:
            power = power.multiply_nonnegative(z_squared)
    tail_upper = ceil_div(9 * P, 4 * (2 * M + 1) * 3 ** (2 * M + 1))
    return Interval(lower_sum, upper_sum + tail_upper)


def log_integer_interval(value: int, log_two: Interval) -> Interval:
    if value < 1:
        raise ValueError("log argument must be positive")
    exponent = value.bit_length() - 1
    power_of_two = 1 << exponent
    remainder = log_ratio_interval(value - power_of_two, value + power_of_two)
    return log_two.scale_nonnegative_integer(exponent).add(remainder)


def sqrt_integer_interval(value: int) -> Interval:
    if value <= 0:
        raise ValueError("square-root argument must be positive")
    scaled_square = value * P * P
    lower = isqrt(scaled_square)
    upper = lower if lower * lower == scaled_square else lower + 1
    return Interval(lower, upper)


def primes_up_to(limit: int) -> list[int]:
    """Deterministic sieve of Eratosthenes."""
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[:2] = b"\x00\x00"
    for prime in range(2, isqrt(limit) + 1):
        if sieve[prime]:
            first = prime * prime
            sieve[first : limit + 1 : prime] = b"\x00" * (
                (limit - first) // prime + 1
            )
    return [number for number in range(2, limit + 1) if sieve[number]]


def generate_certificate() -> dict[str, object]:
    started_ns = perf_counter_ns()
    if tuple(sorted(CUTOFFS)) != CUTOFFS:
        raise AssertionError("cutoffs must be in ascending order")
    if len(CUTOFFS) != len(WEIGHT_NUMERATORS):
        raise AssertionError("one weight is required per cutoff")
    if min(WEIGHT_NUMERATORS) <= 0 or sum(WEIGHT_NUMERATORS) != Q:
        raise AssertionError("weights must be positive and sum exactly to one")

    log_two = log_ratio_interval(1, 3)
    primes = primes_up_to(max(CUTOFFS))
    psi = [[Interval(0, 0) for _ in CUTOFFS] for _ in OBSERVABLES]
    prime_power_count = 0
    for prime in primes:
        logarithm = log_integer_interval(prime, log_two)
        prime_power = prime
        while prime_power <= CUTOFFS[-1]:
            prime_power_count += 1
            first_cutoff = bisect_left(CUTOFFS, prime_power)
            for row, (modulus, residue) in enumerate(OBSERVABLES):
                if prime_power % modulus == residue:
                    for column in range(first_cutoff, len(CUTOFFS)):
                        psi[row][column] = psi[row][column].add(logarithm)
            prime_power *= prime

    square_roots = [sqrt_integer_interval(cutoff) for cutoff in CUTOFFS]
    normalized = []
    residuals = []
    for row, (modulus, residue) in enumerate(OBSERVABLES):
        values = []
        for column, cutoff in enumerate(CUTOFFS):
            # phi(3)=phi(4)=2. Since P is even, cutoff*P/2 is exact.
            center = cutoff * P // 2
            centered = Interval(psi[row][column].lo - center, psi[row][column].hi - center)
            values.append(centered.divide_positive(square_roots[column]))
        weighted_lower = sum(w * value.lo for w, value in zip(WEIGHT_NUMERATORS, values))
        weighted_upper = sum(w * value.hi for w, value in zip(WEIGHT_NUMERATORS, values))
        residual = Interval(weighted_lower // Q, ceil_div(weighted_upper, Q))
        max_absolute_scaled = max(abs(residual.lo), abs(residual.hi))
        passed = max_absolute_scaled * TARGET_DENOMINATOR < P
        if not passed:
            raise AssertionError(f"certificate target failed for modulus {modulus}, residue {residue}")
        normalized.append({
            "modulus": modulus,
            "residue": residue,
            "cutoff_intervals": [interval_record(value) for value in values],
            "psi_intervals": [interval_record(value) for value in psi[row]],
        })
        residuals.append({
            "modulus": modulus,
            "residue": residue,
            **interval_record(residual),
            "absolute_upper_bound_scaled_integer": str(max_absolute_scaled),
            "absolute_upper_bound_decimal_exact": fixed_decimal(max_absolute_scaled),
            "strictly_below_target": passed,
        })

    elapsed_ns = perf_counter_ns() - started_ns
    return {
        "schema_version": 1,
        "certificate_kind": "finite_integer_interval_arithmetic",
        "claim": (
            "For the listed rational positive weights and integer cutoffs, each of the three "
            "weighted means of (psi(x;q,a)-x/2)/sqrt(x) has absolute value strictly below 1/10^13."
        ),
        "scope_limitation": (
            "This validates only the finite example. It does not prove the asymptotic theorem, "
            "RH, GRH, or a numerical bound for the theorem's eventual threshold."
        ),
        "central_bias_included": False,
        "psi_convention": "sum of log(p) over prime powers p^m <= x with p^m congruent to a modulo q",
        "arithmetic": "Python integers only for all certified bounds; no floating-point arithmetic",
        "fixed_point_scale": str(P),
        "decimal_digits": DECIMAL_DIGITS,
        "log_series_terms": M,
        "log_series_tail_upper_scaled_integer": str(
            ceil_div(9 * P, 4 * (2 * M + 1) * 3 ** (2 * M + 1))
        ),
        "log_two_interval": interval_record(log_two),
        "cutoffs": list(CUTOFFS),
        "weights": {
            "numerators": list(WEIGHT_NUMERATORS),
            "common_denominator": Q,
            "sum_of_numerators": sum(WEIGHT_NUMERATORS),
            "all_strictly_positive": min(WEIGHT_NUMERATORS) > 0,
        },
        "weight_discovery": (
            "Separate 80-decimal-digit solve, followed by denominator-10^12 rounding. "
            "The discovery computation is neither run nor trusted by this verifier."
        ),
        "prime_count": len(primes),
        "prime_power_count": prime_power_count,
        "square_root_intervals": [interval_record(value) for value in square_roots],
        "normalized_observable_intervals": normalized,
        "weighted_residual_intervals": residuals,
        "target_absolute_bound": {"numerator": 1, "denominator": TARGET_DENOMINATOR},
        "all_targets_passed": True,
        "runtime_nanoseconds": elapsed_ns,
        "runtime_note": "Timing is not part of the mathematical certificate and varies between runs.",
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output",
        type=Path,
        default=Path(__file__).resolve().parents[1] / "data" / "prime_certificate.json",
        help="JSON certificate destination",
    )
    args = parser.parse_args()
    certificate = generate_certificate()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(certificate, indent=2) + "\n", encoding="utf-8")
    print(f"PASS: exact rational weights sum to one (denominator {Q}).")
    for result in certificate["weighted_residual_intervals"]:
        print(
            f"  q={result['modulus']}, a={result['residue']}: "
            f"[{result['lower_decimal_exact']}, {result['upper_decimal_exact']}]"
        )
    print(f"PASS: all three absolute residuals are strictly below 1/{TARGET_DENOMINATOR}.")
    print(f"Runtime: {certificate['runtime_nanoseconds']} nanoseconds.")
    print(f"Certificate: {args.output}")


if __name__ == "__main__":
    main()

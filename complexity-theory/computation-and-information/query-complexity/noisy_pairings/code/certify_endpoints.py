#!/usr/bin/env python3
"""Exact rational certificates for four binary-noise measurement endpoints.

All arithmetic used to certify the inequalities is integer arithmetic.
The noise is Bernoulli(1/10). Decimal intervals are rounded outward by exact
integer division; they are not floating-point approximations.

Reproduce with:
    python3 code/certify_endpoints.py

The report hashes large integers in their canonical unsigned big-endian
representation rather than printing hundreds of thousands of decimal digits.
"""
from __future__ import annotations
import argparse
import hashlib
import json
from pathlib import Path
import time


def integer_digest(value: int):
    if value < 0:
        raise ValueError("Certificate integers must be nonnegative.")
    data = value.to_bytes(max(1, (value.bit_length() + 7) // 8), "big")
    return {
        "bit_length": value.bit_length(),
        "byte_length": len(data),
        "sha256_unsigned_big_endian": hashlib.sha256(data).hexdigest(),
    }


def decimal_integer(value: int, digits: int):
    scale = 10 ** digits
    return f"{value // scale}.{value % scale:0{digits}d}"


def outward_interval(numerator: int, denominator: int, digits: int = 12):
    if numerator < 0 or denominator <= 0:
        raise ValueError("Expected a nonnegative rational.")
    scale = 10 ** digits
    low = numerator * scale // denominator
    high = (numerator * scale + denominator - 1) // denominator
    assert low * denominator <= numerator * scale <= high * denominator
    return {
        "lower": decimal_integer(low, digits),
        "upper": decimal_integer(high, digits),
        "decimal_places": digits,
        "rounding": "outward, by exact integer division",
    }


def gaussian_binomial_binary(n: int, r: int):
    if not 0 <= r <= n:
        return 0
    numerator = 1
    denominator = 1
    for j in range(r):
        numerator *= (1 << (n - j)) - 1
        denominator *= (1 << (r - j)) - 1
    value, remainder = divmod(numerator, denominator)
    assert remainder == 0
    return value


def alternating_rank_count_binary(n: int, r: int):
    if r < 0 or r > n or r % 2:
        return 0
    s = r // 2
    value = gaussian_binomial_binary(n, r) << (s * (s - 1))
    for j in range(1, s + 1):
        value *= (1 << (2 * j - 1)) - 1
    return value


def packing_certificate(n: int, N: int):
    """Universal success upper bound from the most probable 2^(N-D) noise words."""
    D = n * (n - 1) // 2
    assert N >= D
    budget = 1 << (N - D)
    denominator = 10 ** N
    shell = 1
    power9 = 9 ** N
    previous_volume = 0
    prefix_mass = 0
    for k in range(N + 1):
        volume = previous_volume + shell
        if volume >= budget:
            partial_shell_words = budget - previous_volume
            assert 0 < partial_shell_words <= shell
            numerator = prefix_mass + partial_shell_words * power9
            break
        prefix_mass += shell * power9
        previous_volume = volume
        shell = shell * (N - k) // (k + 1)
        power9 //= 9
    else:
        raise AssertionError("The Hamming volumes must reach the budget.")

    margin = 9 * denominator - 10 * numerator
    assert margin > 0, "Packing success must be strictly below 9/10."
    return {
        "kind": "necessary",
        "matrix_dimension": n,
        "message_dimension": D,
        "samples_tested": N,
        "conclusion": f"No fixed-length strategy of {N} noisy responses has average success at least 9/10.",
        "minimum_samples_at_least": N + 1,
        "last_hamming_shell": k,
        "partial_shell_words": integer_digest(partial_shell_words),
        "success_upper_bound": outward_interval(numerator, denominator),
        "exact_assertion": "10 * success_numerator < 9 * success_denominator",
        "assertion_result": True,
        "numerator": integer_digest(numerator),
        "denominator": integer_digest(denominator),
        "positive_cross_multiplication_margin": integer_digest(margin),
    }


def achievability_certificate(n: int, N: int, R: int):
    """Exact finite rank-split ML bound, using the exact high-rank count."""
    D = n * (n - 1) // 2
    assert 2 <= R <= n and R % 2 == 0
    low_counts = {r: alternating_rank_count_binary(n, r) for r in range(2, R, 2)}
    M_R = (1 << D) - 1 - sum(low_counts.values())
    assert M_R > 0

    # K_R=(2^R+1)^N/2^(RN); high-rank union factor is A*V_k/B.
    A = M_R * ((1 << R) + 1) ** N
    B = 1 << (N * (R + 1))
    threshold_volume = (B + A - 1) // A
    total_noise_numerator = 10 ** N
    assert threshold_volume > 0

    # Aggregate all unsaturated terms before multiplying by the huge factor A.
    shell = 1
    power9 = 9 ** N
    volume = 0
    prefix_mass = 0
    weighted_volume_sum = 0
    for k in range(N + 1):
        volume += shell
        noise_numerator = shell * power9
        if volume >= threshold_volume:
            saturated_tail = total_noise_numerator - prefix_mass
            assert A * volume >= B
            break
        assert A * volume < B
        weighted_volume_sum += noise_numerator * volume
        prefix_mass += noise_numerator
        shell = shell * (N - k) // (k + 1)
        power9 //= 9
    else:
        raise AssertionError("The high-rank union bound must eventually saturate.")

    high_numerator = A * weighted_volume_sum + B * saturated_tail

    # Common denominator:
    # 10^N * 2^[N(R+1)] = 5^N * 2^[N(R+2)].
    denominator = 5 ** N << (N * (R + 2))
    assert denominator == total_noise_numerator * B

    # rho_r=(4*2^r+1)/(5*2^r), since beta=4/5.
    low_numerator = 0
    for r, count in low_counts.items():
        overlap_numerator = (4 * (1 << r) + 1) ** N
        low_numerator += (count * overlap_numerator) << (N * (R + 2 - r))
    numerator = low_numerator + high_numerator
    margin = denominator - 10 * numerator
    assert margin > 0, "Certified ensemble error must be strictly below 1/10."
    success_numerator = denominator - numerator
    return {
        "kind": "sufficient",
        "matrix_dimension": n,
        "message_dimension": D,
        "samples_tested": N,
        "rank_cutoff": R,
        "conclusion": f"There exists a deterministic list of {N} bilinear probes with ML success above 9/10 for every message.",
        "minimum_samples_at_most": N,
        "first_saturated_hamming_shell": k,
        "high_rank_competitors": integer_digest(M_R),
        "ensemble_error_upper_bound": outward_interval(numerator, denominator),
        "ensemble_success_lower_bound": outward_interval(success_numerator, denominator),
        "low_rank_error_term": outward_interval(low_numerator, denominator),
        "high_rank_error_term": outward_interval(high_numerator, denominator),
        "exact_assertion": "10 * error_numerator < error_denominator",
        "assertion_result": True,
        "numerator": integer_digest(numerator),
        "denominator": integer_digest(denominator),
        "positive_cross_multiplication_margin": integer_digest(margin),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output", type=Path,
        default=Path(__file__).resolve().parents[1] / "evidence" / "endpoints_exact.json",
    )
    args = parser.parse_args()
    started = time.time()
    cases = []
    for n, necessary_N, sufficient_N, cutoff in ((50, 2405, 2411, 20), (100, 9531, 9536, 38)):
        cases.append(packing_certificate(n, necessary_N))
        cases.append(achievability_certificate(n, sufficient_N, cutoff))
    report = {
        "title": "Exact rational certificates for 90-percent recovery endpoints",
        "noise": {"field_size": 2, "flip_probability": "1/10"},
        "arithmetic": "Exact integers throughout; inequalities certified by cross multiplication.",
        "decimal_intervals": "Outward rounded by integer division to 12 decimal places.",
        "integer_hash_encoding": "Minimal-length unsigned big-endian bytes; zero would use one zero byte.",
        "large_integer_policy": "Numerators and denominators are regenerated by the script; their byte lengths and SHA-256 hashes are recorded.",
        "scope": "Numerical endpoint certificates for proved finite formulas, not a proof-assistant verification of the paper.",
        "cases": cases,
        "certified_brackets": [
            {"n": 50, "message_dimension": 1225, "minimum_samples": [2406, 2411]},
            {"n": 100, "message_dimension": 4950, "minimum_samples": [9532, 9536]},
        ],
        "result": "PASS",
        "runtime_seconds": round(time.time() - started, 3),
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({
        "result": report["result"],
        "runtime_seconds": report["runtime_seconds"],
        "output": str(args.output),
        "certified_brackets": report["certified_brackets"],
    }, indent=2))
    for case in cases:
        key = "success_upper_bound" if case["kind"] == "necessary" else "ensemble_error_upper_bound"
        interval = case[key]
        print(f"{case['kind']}: n={case['matrix_dimension']}, "
              f"N={case['samples_tested']}, {key} in "
              f"[{interval['lower']}, {interval['upper']}] (exact outward interval)")


if __name__ == "__main__":
    main()


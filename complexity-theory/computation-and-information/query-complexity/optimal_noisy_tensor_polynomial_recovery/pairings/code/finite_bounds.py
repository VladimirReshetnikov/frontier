#!/usr/bin/env python3
"""Evaluate finite BSC/q-ary-symmetric recovery bounds.

Standard-library numerical evaluation of proven formulas, using floating-point
logarithms. These results are not outward-rounded interval certificates and are
not Monte Carlo simulations. See the paper for the proofs.
"""
from __future__ import annotations
import argparse
import csv
import json
import math
from pathlib import Path


def logadd(a, b):
    if a == -math.inf:
        return b
    if b == -math.inf:
        return a
    hi, lo = max(a, b), min(a, b)
    return hi + math.log1p(math.exp(lo - hi))


def log_alternating_rank_count(n, r, q):
    if r < 0 or r > n or r % 2:
        return -math.inf
    if r == 0:
        return 0.0
    lq = math.log(q)
    log_gaussian = r * (n - r) * lq
    for j in range(r):
        log_gaussian += math.log1p(-q ** (j - n)) - math.log1p(-q ** (j - r))
    log_nonsingular = r * (r - 1) / 2 * lq
    for j in range(1, r // 2 + 1):
        log_nonsingular += math.log1p(-q ** (-(2 * j - 1)))
    return log_gaussian + log_nonsingular


def channel(q, p):
    lq = math.log(q)
    entropy = (-(1 - p) * math.log(1 - p) - p * math.log(p / (q - 1))) / lq
    capacity = 1 - entropy
    dispersion = p * (1 - p) * (math.log((q - 1) * (1 - p) / p) / lq) ** 2
    beta = (math.sqrt(1 - p) + math.sqrt((q - 1) * p)) ** 2 / q
    return capacity, dispersion, beta


def hamming_and_noise(N, q, p):
    log_shell = 0.0
    log_volume = -math.inf
    shells, volumes, probabilities = [], [], []
    for k in range(N + 1):
        if k:
            log_shell += math.log(N - k + 1) - math.log(k) + math.log(q - 1)
        log_volume = logadd(log_volume, log_shell)
        log_probability = (log_shell + k * math.log(p / (q - 1))
                           + (N - k) * math.log(1 - p))
        shells.append(log_shell)
        volumes.append(log_volume)
        probabilities.append(math.exp(log_probability))
    # Remove tiny accumulated logarithm errors, not a statistical rescaling.
    total = math.fsum(probabilities)
    probabilities = [x / total for x in probabilities]
    return shells, volumes, probabilities, total


def evaluate(n, N, q, p):
    D = n * (n - 1) // 2
    capacity, dispersion, beta = channel(q, p)
    lq = math.log(q)
    shells, volumes, pmf, pre_normalization_mass = hamming_and_noise(N, q, p)

    # Universal fractional sphere-packing converse:
    # at most q^(N-D) most likely noise words, with a fractional last shell.
    budget = (N - D) * lq
    converse = 0.0
    partial_shell = None
    for k in range(N + 1):
        if volumes[k] < budget:
            converse += pmf[k]
            continue
        previous = volumes[k - 1] if k else -math.inf
        fraction = (math.exp(budget - shells[k]) if k == 0 else
                    math.exp(budget - shells[k]) * (-math.expm1(previous - budget)))
        fraction = min(1.0, max(0.0, fraction))
        converse += fraction * pmf[k]
        partial_shell = k
        break
    converse = min(1.0, max(0.0, converse))

    # Split alternatives by rank; use exact rank counts for the low-rank terms.
    best = None
    log_low = -math.inf
    max_even_rank = n - n % 2
    for R in range(2, max_even_rank + 3, 2):
        if R > 2:
            r = R - 2
            rho = q ** (-r) + (1 - q ** (-r)) * beta
            term = log_alternating_rank_count(n, r, q) + N * math.log(rho)
            log_low = logadd(log_low, term)
        if log_low >= 0:
            # Low-rank sum only increases at later cutoffs, so none can improve.
            break
        low = 0.0 if log_low == -math.inf else math.exp(log_low)
        if R > max_even_rank:
            high = 0.0
            log_density = 0.0
        else:
            log_density = N * math.log1p((q - 1) * q ** (-R))
            base = (D - N) * lq + log_density
            high = math.fsum(
                probability * (1.0 if base + log_volume >= 0
                               else math.exp(base + log_volume))
                for probability, log_volume in zip(pmf, volumes)
            )
        error = min(1.0, low + high)
        if best is None or error < best["error"]:
            best = {
                "error": error, "rank_cutoff": R,
                "low_rank_error_term": low,
                "high_rank_error_term": high,
                "log_high_rank_density_factor": log_density,
            }
    assert best is not None
    lower = max(0.0, 1 - best["error"])
    # This tolerance only checks numerical consistency of the two formulas.
    assert lower <= converse + 1e-8, (n, N, lower, converse)
    third_z = (N * capacity - D + 0.5 * math.log(N) / lq) / math.sqrt(N * dispersion)
    return {
        "q": q, "p": p, "n": n, "dimension": D, "samples": N,
        "capacity": capacity, "dispersion": dispersion,
        "third_order_coordinate": third_z,
        "gaussian_success": 0.5 * math.erfc(-third_z / math.sqrt(2)),
        "success_lower_bound": lower,
        "success_upper_bound": converse,
        "optimized_rank_cutoff": best["rank_cutoff"],
        "low_rank_error_term": best["low_rank_error_term"],
        "high_rank_error_term": best["high_rank_error_term"],
        "partial_noise_shell_in_converse": partial_shell,
        "binomial_mass_before_roundoff_normalization": pre_normalization_mass,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--q", type=int, choices=(2, 3, 4), default=2)
    parser.add_argument("--p", type=float, default=0.1)
    parser.add_argument("--n", type=int, nargs="+", default=[16, 32, 64, 128])
    parser.add_argument("--z", type=float, nargs="+", default=[-2, -1, 0, 1, 2])
    parser.add_argument("--output-prefix", type=Path,
                        default=Path(__file__).resolve().parents[1] / "evidence" / "finite_bounds")
    args = parser.parse_args()
    if not 0 < args.p < 1 - 1 / args.q:
        parser.error("Need 0<p<1-1/q.")
    if any(n < 2 for n in args.n):
        parser.error("Every matrix dimension must be at least two.")
    C, V, _ = channel(args.q, args.p)
    rows = []
    for n in args.n:
        D = n * (n - 1) // 2
        for target in args.z:
            proposed = D / C + math.sqrt(D * V / C ** 3) * target - math.log(D, args.q) / (2 * C)
            N = max(1, round(proposed))
            row = evaluate(n, N, args.q, args.p)
            row["target_third_order_coordinate"] = target
            rows.append(row)
    args.output_prefix.parent.mkdir(parents=True, exist_ok=True)
    json_path = args.output_prefix.with_suffix(".json")
    csv_path = args.output_prefix.with_suffix(".csv")
    report = {
        "method": "Floating-point evaluation of exact finite formulas, not Monte Carlo.",
        "rounding_status": "Not an outward-rounded interval certificate.",
        "noise_channel": "q-ary symmetric, with nonzero symbols each of mass p/(q-1)",
        "rows": rows,
    }
    json_path.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    with csv_path.open("w", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(json.dumps({"rows": len(rows), "json": str(json_path), "csv": str(csv_path)}, indent=2))
    for row in rows:
        print("n={n:3d} N={samples:6d} z={third_order_coordinate:+.3f} "
              "success in [{success_lower_bound:.5f}, {success_upper_bound:.5f}] "
              "Gaussian={gaussian_success:.5f} R={optimized_rank_cutoff}".format(**row))


if __name__ == "__main__":
    main()


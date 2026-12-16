#!/usr/bin/env python3
"""Numerical illustrations for recovery from polynomially sampled magnitudes.

This script illustrates, but does not prove, the qualitative theorem.  Its
analytic truncation bound is rigorous; floating-point observations are labelled
as observations and are not interval certificates.

Example: sigma=2, P(n)=2*pi*n^2/log(6), and the quartic character modulo 5
with chi(2)=i.  We form log|L(sigma+iP(n),chi)| from its absolutely convergent
prime-power logarithm, truncated at p^k <= R.  For R>=1 the omitted absolute
sum is at most sum_{m>R} m^(-2) <= 1/R.  Consequently the truncation error in
the demodulated estimator for chi(p) is at most 2*p^2/R, uniformly in N.

No finite-N equidistribution bound is claimed here.  In particular, the table
is numerical evidence about convergence, not a certified reconstruction.

Dependencies: Python 3.10+, numpy, matplotlib, mpmath.  Run from any directory:
    python3 scripts/polynomial_demo.py
Outputs are placed in ../results and ../figures relative to this script.
"""

from __future__ import annotations

import argparse
from fractions import Fraction
import json
import math
import os
from pathlib import Path
import time

# Avoid large thread startup costs for the small block products below.
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")

import mpmath as mp
import numpy as np


UNIT_LOGS_MOD_5 = {1: 0, 2: 1, 3: 3, 4: 2}
CHI_VALUES = (0j, 1 + 0j, 1j, -1j, -1 + 0j)


def primes_up_to(bound: int) -> list[int]:
    sieve = np.ones(bound + 1, dtype=bool)
    sieve[:2] = False
    for p in range(2, math.isqrt(bound) + 1):
        if sieve[p]:
            sieve[p * p :: p] = False
    return np.flatnonzero(sieve).tolist()


def logarithm_terms(bound: int) -> tuple[np.ndarray, np.ndarray]:
    """Return log(m)/log(6) and chi(p)^k/(k*m^2) for m=p^k<=bound.

    Frequencies are first computed at 70 decimal digits and then rounded to
    numpy.longdouble, so large quadratic phases can be reduced modulo one
    before calling double-precision sine and cosine.
    """
    frequencies: list[np.longdouble] = []
    coefficients: list[complex] = []
    with mp.workdps(70):
        log_six = mp.log(6)
        for p in primes_up_to(bound):
            if p == 5:
                continue
            logarithm_ratio = mp.log(p) / log_six
            m, k = p, 1
            while m <= bound:
                frequencies.append(np.longdouble(str(k * logarithm_ratio)))
                coefficients.append(CHI_VALUES[p % 5] ** k / (k * m * m))
                m *= p
                k += 1
    return np.asarray(frequencies, dtype=np.longdouble), np.asarray(coefficients)


def phases(n: np.ndarray, frequencies: np.ndarray) -> np.ndarray:
    """Reduce n^2*frequency modulo one using extended precision."""
    squares = n.astype(np.longdouble) ** 2
    turns = np.remainder(squares[:, None] * frequencies[None, :], 1)
    return np.asarray(turns, dtype=np.float64) * (2 * np.pi)


def evaluate_log_magnitudes(
    n_max: int, frequencies: np.ndarray, coefficients: np.ndarray, block: int
) -> np.ndarray:
    values = np.empty(n_max, dtype=np.float64)
    for start in range(0, n_max, block):
        stop = min(n_max, start + block)
        theta = phases(np.arange(start + 1, stop + 1), frequencies)
        # Re[(a+ib)e^{-it}] = a*cos(t)+b*sin(t).
        values[start:stop] = (
            np.cos(theta) @ coefficients.real
            + np.sin(theta) @ coefficients.imag
        )
    return values


def i_power(exponent: int) -> tuple[int, int]:
    return ((1, 0), (0, 1), (-1, 0), (0, -1))[exponent % 4]


def exact_character_check() -> dict:
    """Orthogonality over units modulo 5, using integer arithmetic only."""
    table = [[i_power(j * UNIT_LOGS_MOD_5[a]) for a in (1, 2, 3, 4)] for j in range(4)]
    matrix = []
    for j in range(4):
        row = []
        for k in range(4):
            products = [i_power((j - k) * UNIT_LOGS_MOD_5[a]) for a in (1, 2, 3, 4)]
            entry = [sum(v[0] for v in products), sum(v[1] for v in products)]
            assert entry == ([4, 0] if j == k else [0, 0])
            row.append(entry)
        matrix.append(row)
    return {
        "arithmetic": "exact integer arithmetic in Z[i]",
        "units": [1, 2, 3, 4],
        "characters_as_real_imag_pairs": table,
        "orthogonality_matrix_as_real_imag_pairs": matrix,
        "passed": True,
    }


def proportional_to(vector: dict[int, int], base: dict[int, int]) -> Fraction | None:
    """Return the exact nonzero rational multiple, or None."""
    support = {p for p, value in vector.items() if value}
    base_support = {p for p, value in base.items() if value}
    if not support or support != base_support:
        return None
    p = min(base_support)
    multiple = Fraction(vector[p], base[p])
    if all(Fraction(vector[q]) == multiple * base[q] for q in base_support):
        return multiple
    return None


def exact_resonance_checks() -> list[dict]:
    """Finite support-vector checks of the prime-log resonance mechanism.

    For a=2*pi/log(r), rationality of a*(lambda-mu)/(2*pi) is equivalent
    to proportionality of prime-exponent vectors.  This equivalence uses
    unique factorization in the mathematical proof; the checks below verify
    concrete finite instances with Fraction, never numerical log comparisons.
    """
    candidate_primes = (2, 3, 5, 7, 11, 13)
    signed_frequencies = [(p, k) for p in candidate_primes for k in range(-6, 7) if k]
    cases = [
        ("r=2", {2: 1}),
        ("r=6", {2: 1, 3: 1}),
        ("r=4/27", {2: 2, 3: -3}),
        ("r=30", {2: 1, 3: 1, 5: 1}),
    ]
    results = []
    for name, base in cases:
        exceptional: set[int] = set()
        witnesses = []
        count = 0
        for index, (p, k) in enumerate(signed_frequencies):
            for q, ell in signed_frequencies[index + 1 :]:
                difference = {p: k}
                difference[q] = difference.get(q, 0) - ell
                difference = {r: value for r, value in difference.items() if value}
                multiple = proportional_to(difference, base)
                if multiple is None:
                    continue
                count += 1
                exceptional.update((p, q))
                if len(witnesses) < 4:
                    witnesses.append({
                        "first": [p, k], "second": [q, ell],
                        "difference_vector": difference,
                        "multiple": str(multiple),
                    })
        assert len(exceptional) <= 2
        if name == "r=6":
            assert exceptional == {2, 3}
        if name == "r=30":
            assert not exceptional
        results.append({
            "case": name,
            "base_vector": base,
            "frequency_primes": list(candidate_primes),
            "signed_powers_tested": [-6, -5, -4, -3, -2, -1, 1, 2, 3, 4, 5, 6],
            "nonzero_resonant_pairs": count,
            "exceptional_primes_in_enumeration": sorted(exceptional),
            "witnesses": witnesses,
            "arithmetic": "exact fractions and integer prime-support vectors",
            "passed": True,
        })
    return results


def alias_example(n_max: int) -> tuple[dict, np.ndarray, np.ndarray]:
    """Two different one-prime Euler factors with identical sampled magnitudes.

    F(s)=(1-(2/3)^2*2^{-s})^{-1}, G(s)=(1-3^{-s})^{-1}.
    At s=2+iP(n), both local radii are 1/9, and the two phases are conjugate
    because P(n)*log(6)=2*pi*n^2.  Equality is exact mathematically.
    """
    with mp.workdps(70):
        frequencies = np.asarray(
            [np.longdouble(str(mp.log(p) / mp.log(6))) for p in (2, 3)]
        )
    theta = phases(np.arange(1, n_max + 1), frequencies)
    magnitudes = 1 / np.abs(1 - np.exp(-1j * theta) / 9)
    difference = np.max(np.abs(magnitudes[:, 0] - magnitudes[:, 1]))
    high_precision_residuals = []
    with mp.workdps(80):
        for n in (1, 2, 17, 257, n_max):
            p_n = 2 * mp.pi * n * n / mp.log(6)
            f = abs(1 / (1 - mp.exp(-1j * p_n * mp.log(2)) / 9))
            g = abs(1 / (1 - mp.exp(-1j * p_n * mp.log(3)) / 9))
            high_precision_residuals.append({"n": n, "absolute_residual": str(abs(f - g))})
    return {
        "F": "(1-(2/3)^2 * 2^(-s))^(-1)",
        "G": "(1-3^(-s))^(-1)",
        "sample_curve": "s=2+2*pi*i*n^2/log(6)",
        "exact_reason": "Both local radii are 1/9; the phases are conjugate since P(n)*log(6)=2*pi*n^2.",
        "maximum_observed_float64_residual": float(difference),
        "mpmath_decimal_digits": 80,
        "high_precision_residuals": high_precision_residuals,
        "interpretation": "The formula proves equality; these residuals only measure numerical roundoff.",
    }, magnitudes[:, 0], magnitudes[:, 1]


def high_precision_spot_check(
    bound: int, n_values: list[int], approximate_values: np.ndarray
) -> dict:
    """Independently reevaluate the same truncated sum at 60 decimal digits."""
    residuals = []
    with mp.workdps(60):
        primes = primes_up_to(bound)
        for n in n_values:
            p_n = 2 * mp.pi * n * n / mp.log(6)
            total = mp.mpf(0)
            for p in primes:
                if p == 5:
                    continue
                m, k = p, 1
                discrete_log = UNIT_LOGS_MOD_5[p % 5]
                while m <= bound:
                    real, imag = i_power(discrete_log * k)
                    angle = p_n * mp.log(m)
                    total += (real * mp.cos(angle) + imag * mp.sin(angle)) / (k * m * m)
                    m *= p
                    k += 1
            residual = abs(total - mp.mpf(float(approximate_values[n - 1])))
            residuals.append({"n": n, "absolute_residual": float(residual)})
    return {
        "decimal_digits": 60,
        "same_truncated_series": True,
        "observations": residuals,
        "maximum_observed_residual": max(item["absolute_residual"] for item in residuals),
        "is_uniform_or_interval_certificate": False,
    }


def make_figure(rows: list[dict], alias_f: np.ndarray, alias_g: np.ndarray, output: Path) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 10,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.titleweight": "bold", "savefig.bbox": "tight",
        "pdf.fonttype": 42,
    })
    fig, (left, right) = plt.subplots(1, 2, figsize=(10.6, 4.6))
    fig.subplots_adjust(left=.08, right=.985, bottom=.22, top=.77, wspace=.30)
    palette = {7: "#126782", 11: "#d47732", 13: "#76569a"}
    for p, color in palette.items():
        selected = [row for row in rows if row["prime"] == p]
        left.loglog(
            [row["N"] for row in selected],
            [row["absolute_error_against_exact_character"] for row in selected],
            marker="o", linewidth=1.7, markersize=4, color=color, label=f"p = {p}",
        )
    left.set_title("A. Recovery at nonexceptional primes", loc="left", pad=12, fontsize=10.5)
    left.set_xlabel("Number of magnitude samples N")
    left.set_ylabel(r"Observed error $|\widehat\chi_N(p)-\chi(p)|$")
    left.grid(alpha=.18, which="both")
    left.legend(frameon=False)

    n = np.arange(1, 33)
    right.plot(n, alias_f[:32], color="#126782", lw=1.8, label="F")
    right.plot(n, alias_g[:32], "o", color="#d47732", ms=4.0, markerfacecolor="none", label="G")
    right.set_title("B. Exact ambiguity at primes 2 and 3", loc="left", pad=12, fontsize=10.5)
    right.set_xlabel("Sample index n")
    right.set_ylabel("Sampled magnitude")
    right.grid(alpha=.18)
    right.legend(frameon=False)
    fig.suptitle(r"Polynomial magnitude samples: $P(n)=2\pi n^2/\log 6$, $\sigma=2$", fontsize=13, y=.97)
    fig.text(.5, .045, "Numerical illustrations.  The proof establishes convergence and the exact alias; finite-N errors are not certified.",
             ha="center", fontsize=8.2, color="#555555")
    output.mkdir(parents=True, exist_ok=True)
    fig.savefig(output / "polynomial_recovery.pdf")
    fig.savefig(output / "polynomial_recovery.png", dpi=180)
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cutoff", type=int, default=65536)
    parser.add_argument("--n-max", type=int, default=16384)
    parser.add_argument("--block", type=int, default=128)
    parser.add_argument("--skip-figure", action="store_true")
    args = parser.parse_args()
    if args.cutoff < 16 or args.n_max < 256 or args.block < 1:
        parser.error("Require cutoff>=16, n-max>=256, and block>=1.")

    started = time.perf_counter()
    base = Path(__file__).resolve().parents[1]
    results_dir = base / "results"
    results_dir.mkdir(parents=True, exist_ok=True)
    frequencies, coefficients = logarithm_terms(args.cutoff)
    values = evaluate_log_magnitudes(args.n_max, frequencies, coefficients, args.block)
    sizes = [2**k for k in range(8, args.n_max.bit_length()) if 2**k <= args.n_max]
    if sizes[-1] != args.n_max:
        sizes.append(args.n_max)
    probe_primes = (7, 11, 13)
    with mp.workdps(70):
        probe_frequencies = np.asarray(
            [np.longdouble(str(mp.log(p) / mp.log(6))) for p in probe_primes]
        )
    theta = phases(np.arange(1, args.n_max + 1), probe_frequencies)
    partial = np.cumsum(values[:, None] * np.exp(1j * theta), axis=0)
    rows = []
    for N in sizes:
        for j, p in enumerate(probe_primes):
            estimate = 2 * p * p * partial[N - 1, j] / N
            target = CHI_VALUES[p % 5]
            rows.append({
                "N": N, "prime": p,
                "estimate": {"real": float(estimate.real), "imag": float(estimate.imag)},
                "exact_character": {"real": float(target.real), "imag": float(target.imag)},
                "absolute_error_against_exact_character": float(abs(estimate - target)),
                "rigorous_log_series_truncation_contribution_bound": 2 * p * p / args.cutoff,
            })
    alias, alias_f, alias_g = alias_example(args.n_max)
    spot_check = high_precision_spot_check(args.cutoff, [1, args.n_max], values)
    if not args.skip_figure:
        make_figure(rows, alias_f, alias_g, base / "figures")
    result = {
        "purpose": "Numerical evidence and exact finite checks; not a proof of the main theorem.",
        "sigma": 2,
        "sampling_polynomial": "2*pi*n^2/log(6)",
        "character_modulus": 5,
        "character_values_by_residue": ["0", "1", "i", "-i", "-1"],
        "prime_power_cutoff": args.cutoff,
        "number_of_nonzero_log_series_terms": int(coefficients.size),
        "sample_count": args.n_max,
        "rigorous_uniform_log_series_tail_bound": 1 / args.cutoff,
        "tail_proof": "Coefficients have modulus <=1; sum_{m>R}m^(-2) <= integral_R^infinity x^(-2)dx = 1/R.",
        "floating_point_policy": {
            "phase_reduction": "70-digit frequency preparation; longdouble quadratic phases reduced modulo one; float64 sin/cos and summation",
            "longdouble_epsilon": float(np.finfo(np.longdouble).eps),
            "float64_epsilon": float(np.finfo(np.float64).eps),
            "uniform_roundoff_bound_certified": False,
            "high_precision_spot_check": spot_check,
        },
        "finite_N_equidistribution_error_bound": None,
        "decoder_table": rows,
        "resonant_alias_example": alias,
        "character_orthogonality": exact_character_check(),
        "resonance_support_checks": exact_resonance_checks(),
        "elapsed_seconds": time.perf_counter() - started,
    }
    destination = results_dir / "polynomial_demo.json"
    destination.write_text(json.dumps(result, indent=2) + "\n")
    print(f"Saved {destination}")
    print(f"Terms: {coefficients.size}; samples: {args.n_max}; cutoff: {args.cutoff}")
    print("N      p     estimate (real, imag)              absolute error")
    for row in rows:
        z = row["estimate"]
        print(f"{row['N']:5d}  {row['prime']:5d}  ({z['real']: .7f}, {z['imag']: .7f})  {row['absolute_error_against_exact_character']:.7g}")
    print(f"Observed alias residual: {alias['maximum_observed_float64_residual']:.3g}")
    print(f"Observed 60-digit spot-check residual: {spot_check['maximum_observed_residual']:.3g}")
    print(f"Runtime: {result['elapsed_seconds']:.2f} s")


if __name__ == "__main__":
    main()

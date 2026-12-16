#!/usr/bin/env python3
"""Reproducible illustrations; floating evaluations are not proof certificates.

Dependencies: numpy, scipy, matplotlib. All number-theoretic computations are
performed locally. Exact Fraction checks for the 65/63 moment are separate from
the floating Euler-product illustrations.
"""
from __future__ import annotations

import argparse
import csv
from fractions import Fraction
import json
import math
from pathlib import Path

import numpy as np
from scipy.stats import ks_2samp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

NAMES = ["zeta", "chi_minus3", "beta", "chi5", "zeta_over_beta"]
LABELS = [r"$\zeta$", r"$L(\chi_{-3})$", r"$\beta$", r"$L(\chi_5)$", r"$\zeta/\beta$"]
COEFFICIENTS = np.array([[1,0,0,0], [0,1,0,0], [0,0,1,0],
                         [0,0,0,1], [1,0,-1,0]], dtype=int)


def primes_through(limit: int) -> np.ndarray:
    sieve = np.ones(limit+1, dtype=bool)
    sieve[:2] = False
    for p in range(2, math.isqrt(limit)+1):
        if sieve[p]:
            sieve[p*p::p] = False
    return np.flatnonzero(sieve)


def characters(primes: np.ndarray) -> np.ndarray:
    return np.array([
        np.ones(len(primes), dtype=int),
        np.array([0,1,-1])[primes % 3],
        np.array([0,1,0,-1])[primes % 4],
        np.array([0,1,-1,-1,1])[primes % 5],
    ])


def local_logs(cosines: np.ndarray, weights: np.ndarray, chars: np.ndarray) -> np.ndarray:
    out = np.empty((cosines.shape[0], 4))
    for j, chi in enumerate(chars):
        selected = chi != 0
        w = weights[selected]
        z = -2.0*cosines[:, selected]*(chi[selected]*w)+w*w
        out[:, j] = -0.5*np.log1p(z).sum(axis=1)
    return out


def evaluate_schedule(n_values, primes, chars, sigma, schedule, batch=512):
    weights = primes.astype(float)**(-sigma)
    logs = np.log(primes.astype(float))
    ans = np.empty((len(n_values), 5))
    for start in range(0, len(n_values), batch):
        ns = n_values[start:start+batch]
        n2 = ns.astype(np.int64)**2
        if schedule == "resonant":
            phases = np.remainder(n2[:, None]*(2*np.pi*logs/(3*np.log(2.0))), 2*np.pi)
            # Avoid large-argument roundoff at the deliberately resonant prime.
            phases[:, 0] = (n2 % 3)*(2*np.pi/3)
        elif schedule == "generic_candidate":
            phases = np.remainder(n2[:, None]*(logs/7.0), 2*np.pi)
        else:
            raise ValueError(schedule)
        base = local_logs(np.cos(phases), weights, chars)
        ans[start:start+len(ns)] = base @ COEFFICIENTS.T
    return ans


def random_phase_ratio(count, primes, chars, sigma, resonant, rng, batch=512):
    """Stratified p=2 periodic phase; all other prime phases independent Haar."""
    selected = chars[2] != 1  # beta=1 cancels identically from log(zeta/beta)
    pp = primes[selected]
    ww = pp.astype(float)**(-sigma)
    beta = chars[2, selected]
    result = np.empty(count)
    for start in range(0, count, batch):
        k = min(batch, count-start)
        phase = rng.uniform(0, 2*np.pi, size=(k, len(pp)))
        if resonant:
            ns = np.arange(start+1, start+k+1, dtype=np.int64)
            phase[:, 0] = (ns*ns % 3)*(2*np.pi/3)
        cosines = np.cos(phase)
        a = -0.5*np.log1p(-2*ww*cosines+ww*ww).sum(axis=1)
        b = -0.5*np.log1p(-2*(beta*ww)*cosines+(beta*ww)**2).sum(axis=1)
        result[start:start+k] = a-b
    return result


def best_interval(values, halfwidth):
    ordered = np.sort(np.asarray(values))
    rights = np.searchsorted(ordered, ordered+2*halfwidth, side="right")
    counts = rights-np.arange(len(ordered))
    left = int(np.argmax(counts))
    right = int(rights[left])
    return int(counts[left]), float((ordered[left]+ordered[right-1])/2)


def write_csv(path, rows):
    with path.open("w", newline="") as stream:
        out = csv.DictWriter(stream, fieldnames=list(rows[0]))
        out.writeheader()
        out.writerows(rows)


def exact_moment_checks():
    F = Fraction
    r = F(1, 4)
    poisson_zero = (1+r)/(1-r)
    poisson_third = (1-r*r)/(1+r+r*r)
    poisson_average = (poisson_zero+2*poisson_third)/3
    geometric = 1+2*r**3/(1-r**3)
    assert poisson_average == geometric == F(65, 63)
    rows = []
    for cutoff in [16, 64, 256, 1024]:
        s4 = [F(0)]
        for j in range(1, cutoff+1):
            s4.append(s4[-1]+F(1, j**4))
        predicted = s4[cutoff]
        multiplier = 8
        while multiplier <= cutoff:
            predicted += 2*F(1, multiplier**2)*s4[cutoff//multiplier]
            multiplier *= 8
        # Independent grouping of ordered pairs in the finite Dirichlet square.
        # Imaginary rational Gauss means cancel for reciprocal ratios. Their
        # real part is 1 precisely when the ratio is an integral power of 8.
        groups = {}
        for j in range(1, cutoff+1):
            odd, exponent = j, 0
            while odd % 2 == 0:
                odd //= 2
                exponent += 1
            key = (odd, exponent % 3)
            groups[key] = groups.get(key, F(0))+F(1, j*j)
        grouped = sum((v*v for v in groups.values()), F(0))
        assert predicted == grouped
        rows.append({"dirichlet_cutoff": cutoff,
                     "finite_mean": float(predicted),
                     "finite_mean_over_diagonal": float(predicted/s4[cutoff]),
                     "exact_grouped_identity": True,
                     "exact_numerator": str(predicted.numerator),
                     "exact_denominator": str(predicted.denominator)})
    return {"poisson_at_zero": str(poisson_zero),
            "poisson_at_one_third": str(poisson_third),
            "poisson_average": str(poisson_average),
            "geometric_average": str(geometric),
            "finite_dirichlet_checks": rows}


def save_plot(fig, stem, output):
    figure_output = output.parent / "figures"
    figure_output.mkdir(parents=True, exist_ok=True)
    fig.savefig(figure_output/(stem+".pdf"), bbox_inches="tight")
    fig.savefig(figure_output/(stem+".png"), dpi=180, bbox_inches="tight")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--samples", type=int, default=30000)
    parser.add_argument("--prime-limit", type=int, default=10000)
    parser.add_argument("--seed", type=int, default=20261129)
    parser.add_argument("--output", type=Path, default=Path(__file__).resolve().parents[1]/"data")
    args = parser.parse_args()
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(args.seed)
    sigma = 2.0
    primes = primes_through(args.prime_limit)
    chars = characters(primes)
    ns = np.arange(1, args.samples+1, dtype=np.int64)
    tail = 1/((sigma-1)*args.prime_limit**(sigma-1)*(1-args.prime_limit**(-sigma)))
    schedules = ["resonant", "generic_candidate"]
    values = {}
    for schedule in schedules:
        print("Evaluating", schedule, "with", args.samples, "samples and", len(primes), "primes", flush=True)
        values[schedule] = evaluate_schedule(ns, primes, chars, sigma, schedule)
    np.savez_compressed(output/"sample_log_magnitudes.npz", n=ns, primes=primes,
                        **values)

    tolerances = [0.2,0.1,0.05,0.02,0.01,0.005,0.002,0.001,0.0005]
    collisions = []
    for schedule in schedules:
        for i in range(len(NAMES)):
            for j in range(i+1, len(NAMES)):
                differences = values[schedule][:, i]-values[schedule][:, j]
                pair_tail = int(np.abs(COEFFICIENTS[i]-COEFFICIENTS[j]).sum())*tail
                for tolerance in tolerances:
                    count, center = best_interval(differences, tolerance)
                    collisions.append({"schedule": schedule, "packet_a": NAMES[i],
                                       "packet_b": NAMES[j], "halfwidth": tolerance,
                                       "best_count": count, "best_fraction": count/args.samples,
                                       "best_center": center,
                                       "zero_center_fraction": float(np.mean(np.abs(differences)<=tolerance)),
                                       "pair_log_tail_bound": pair_tail})
    write_csv(output/"collision_fractions.csv", collisions)

    retained = np.flatnonzero(ns % 100 == 1)
    corrupted_count = int(0.4*len(retained))
    corrupted = np.zeros(len(retained), dtype=bool)
    # A fixed adversarial replacement strategy concentrates the first 40%
    # of retained observations exactly on a selected rival's calibrated curve.
    corrupted[:corrupted_count] = True
    truth, rival, calibration, noise = 0, 2, 0.37, 1e-4
    halfwidth = noise+2*tail  # covers the largest individual dictionary tail
    score_rows = []
    observations = []
    for schedule in schedules:
        curves = values[schedule][retained]
        observed = curves[:, truth]+calibration+rng.uniform(-noise, noise, len(retained))
        observed[corrupted] = curves[corrupted, rival]+calibration
        for j, name in enumerate(NAMES):
            score, fitted = best_interval(observed-curves[:, j], halfwidth)
            score_rows.append({"schedule": schedule, "candidate": name,
                               "consensus_score": score,
                               "retained_count": len(retained),
                               "retained_fraction": len(retained)/args.samples,
                               "corrupted_count": corrupted_count,
                               "honest_count": len(retained)-corrupted_count,
                               "fitted_log_calibration": fitted,
                               "consensus_halfwidth": halfwidth})
        for k, idx in enumerate(retained):
            observations.append({"schedule": schedule, "n": int(ns[idx]),
                                 "observed_log_magnitude": observed[k],
                                 "corrupted": bool(corrupted[k]),
                                 "truth_truncated_log_magnitude": curves[k, truth],
                                 "rival_truncated_log_magnitude": curves[k, rival]})
    write_csv(output/"consensus_scores.csv", score_rows)
    write_csv(output/"retained_observations.csv", observations)

    print("Drawing phase-model samples", flush=True)
    random_resonant = random_phase_ratio(args.samples, primes, chars, sigma, True, rng)
    random_haar = random_phase_ratio(args.samples, primes, chars, sigma, False, rng)
    distribution_rows = []
    for schedule, model in [("resonant", random_resonant), ("generic_candidate", random_haar)]:
        actual = values[schedule][:, 4]
        ks = ks_2samp(actual, model)
        distribution_rows.append({"schedule": schedule,
                                  "sample_mean": float(actual.mean()),
                                  "phase_model_mean": float(model.mean()),
                                  "sample_std": float(actual.std()),
                                  "phase_model_std": float(model.std()),
                                  "descriptive_KS_distance": float(ks.statistic),
                                  "note": "KS is descriptive only: polynomial samples are dependent."})
    np.savez_compressed(output/"phase_model_samples.npz", resonant=random_resonant,
                        haar=random_haar)

    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "axes.labelcolor": "#273444", "text.color": "#273444",
                         "axes.titleweight": "bold", "figure.facecolor": "white",
                         "savefig.facecolor": "white"})
    blue, orange = "#2864A5", "#C96C26"
    fig, axes = plt.subplots(1, 2, figsize=(10.4, 3.6), sharey=True)
    for ax, schedule, model, title in zip(
            axes, schedules, [random_resonant, random_haar],
            [r"Resonant: $P(n)=2\pi n^2/(3\log 2)$", r"Comparison: $P(n)=n^2/7$"]):
        actual = values[schedule][:, 4]
        bins = np.linspace(min(actual.min(), model.min()), max(actual.max(), model.max()), 76)
        ax.hist(actual, bins=bins, density=True, histtype="step", linewidth=1.6,
                color=blue, label="Polynomial samples")
        ax.hist(model, bins=bins, density=True, alpha=0.24, color=orange,
                label="Independent prime phases")
        ax.set_title(title, fontsize=11)
        ax.set_xlabel(r"$\log|\zeta(2+it)|-\log|\beta(2+it)|$")
        ax.grid(axis="y", alpha=.16)
    axes[0].set_ylabel("Empirical density")
    axes[0].legend(frameon=False, fontsize=9, loc="upper left")
    fig.suptitle("A resonant prime changes the limiting magnitude law", fontsize=13, y=1.02)
    fig.text(.5, -.03, f"{args.samples:,} samples; Euler primes ≤ {args.prime_limit:,}. Floating illustration, not a proof.",
             ha="center", fontsize=9, color="#596675")
    fig.tight_layout()
    save_plot(fig, "phase_distribution", output)

    fig, ax = plt.subplots(figsize=(6.8, 4.2))
    for schedule, color, label in zip(schedules, [blue, orange], ["Resonant schedule", "Comparison schedule"]):
        worst = [max(r["best_fraction"] for r in collisions
                     if r["schedule"] == schedule and r["halfwidth"] == tolerance)
                 for tolerance in tolerances]
        ax.loglog(tolerances, worst, "o-", color=color, markersize=4, label=label)
    ax.set_xlabel(r"Tolerance $\varepsilon$ (log magnitude)")
    ax.set_ylabel("Largest observed collision fraction")
    ax.set_title("Small intervals capture fewer candidate collisions", fontsize=12)
    ax.legend(frameon=False)
    ax.grid(which="both", alpha=.15)
    fig.text(.5, -.03, "Maximum over all 10 dictionary pairs and all additive calibration shifts.\n"
             "Values concern truncated Euler products; this finite sample establishes no universal rate.",
             ha="center", fontsize=8.5, color="#596675")
    fig.tight_layout()
    save_plot(fig, "collision_concentration", output)

    fig, ax = plt.subplots(figsize=(8.0, 4.1))
    positions = np.arange(len(NAMES))
    for j, (schedule, color, label) in enumerate(zip(schedules, [blue, orange], ["Resonant", "Comparison"])):
        scores = [next(r["consensus_score"] for r in score_rows
                       if r["schedule"] == schedule and r["candidate"] == name) for name in NAMES]
        bars = ax.bar(positions+(j-.5)*.34, scores, width=.32, color=color, label=label)
        ax.bar_label(bars, padding=3, fontsize=9)
    ax.set_xticks(positions, LABELS)
    ax.set_ylabel("Largest calibrated consensus")
    ax.set_ylim(0, 1.22*max(r["consensus_score"] for r in score_rows))
    ax.set_title("Identification after 99% erasures and 40% replacements", fontsize=12)
    ax.legend(frameon=False, loc="upper right")
    ax.grid(axis="y", alpha=.15)
    ax.set_axisbelow(True)
    fig.text(.5, -.035, f"Truth: ζ; replacement curve: β; {len(retained)} retained values; "
             f"unknown log calibration {calibration:.2f}.\n"
             f"Bounded honest log noise {noise:g}; consensus halfwidth {halfwidth:.7f}.",
             ha="center", fontsize=8.5, color="#596675")
    fig.tight_layout()
    save_plot(fig, "consensus_recovery", output)

    exact = exact_moment_checks()
    (output/"exact_moment_checks.json").write_text(json.dumps(exact, indent=2)+"\n")
    write_csv(output/"second_moment_checks.csv",
              [{k:v for k,v in row.items() if not k.startswith("exact_")}
               for row in exact["finite_dirichlet_checks"]])
    final = {"sample_count_per_schedule": args.samples, "prime_limit": args.prime_limit,
             "number_of_primes": len(primes), "sigma": sigma, "seed": args.seed,
             "single_log_L_uniform_Euler_tail_bound": tail,
             "largest_individual_dictionary_tail_bound": 2*tail,
             "evaluation_status": "Floating Euler products. Analytic tail bound excludes floating roundoff.",
             "generic_schedule_status": "P(n)=n^2/7 is a comparison illustration; no nonresonance proof is asserted here.",
             "dictionary": NAMES, "distribution_comparisons": distribution_rows,
             "consensus_scores": score_rows,
             "exact_moment_ratio": exact["poisson_average"],
             "scope": "Finite numerical examples and exact finite algebra checks support presentation, not general proofs."}
    (output/"demo_summary.json").write_text(json.dumps(final, indent=2)+"\n")
    print(json.dumps(final, indent=2), flush=True)


if __name__ == "__main__":
    main()

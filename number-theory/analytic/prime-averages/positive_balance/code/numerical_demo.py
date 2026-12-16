#!/usr/bin/env python3
"""Reproduce two finite illustrations of sparse positive balancing.

Run from any directory:
    python3 /path/to/positive_balance/code/numerical_demo.py

Dependencies: Python 3, NumPy, SciPy, Matplotlib.
Outputs, relative to this script's parent project directory:
    data/numerical_demo.json
    figures/positive_balance_demo.pdf

These are floating-point numerical illustrations, not proofs of an analytic
theorem, RH, GRH, or a uniform statement about primes. The first experiment
preserves a *sampled* Gaussian mean. The second solves a finite convex
feasibility problem for three actual von Mangoldt sums. No random sampling,
external data, network access, or files of size proportional to the sieve are
used. The default sieve limit is one million, and arrays remain in memory.
"""

from __future__ import annotations

import hashlib
import json
import math
import os
from pathlib import Path
import platform

os.environ.setdefault("MPLCONFIGDIR", "/tmp/grh_positive_balance_mpl")

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, MaxNLocator
import numpy as np
import scipy
from scipy.optimize import linprog


PROJECT = Path(__file__).resolve().parents[1]
DATA_DIR = PROJECT / "data"
FIGURE_DIR = PROJECT / "figures"
MOMENT_TOL = 1e-10


def sparse_rule(values: np.ndarray, target: np.ndarray, cost: np.ndarray):
    """Find a basic feasible positive rule and refine its active weights.

`values` has one row per observable and one column per candidate point.
The equality for the constant function is included explicitly. Row scaling
only improves numerical conditioning; it does not change the constraints.
HiGHS dual simplex returns a basic solution, with at most D+1 active weights.
"""
    d, n = values.shape
    assert target.shape == (d,) and cost.shape == (n,)
    matrix = np.vstack([np.ones(n), values])
    rhs = np.r_[1.0, target]
    row_scale = np.maximum(np.max(np.abs(matrix), axis=1), 1.0)
    result = linprog(
        cost,
        A_eq=matrix / row_scale[:, None],
        b_eq=rhs / row_scale,
        bounds=(0.0, None),
        method="highs-ds",
        options={
            "primal_feasibility_tolerance": 1e-9,
            "dual_feasibility_tolerance": 1e-9,
        },
    )
    if not result.success:
        raise RuntimeError(f"Positive-rule LP failed: {result.message}")
    support = np.flatnonzero(result.x > 1e-9)
    assert 1 <= support.size <= d + 1, (support.size, d)
    # The support has already been selected by the nonnegative LP. This
    # least-squares solve removes ordinary solver feasibility roundoff.
    weights = np.linalg.lstsq(matrix[:, support], rhs, rcond=None)[0]
    assert np.min(weights) > -1e-12
    weights = np.maximum(weights, 0.0)
    weights /= np.sum(weights)
    residual = matrix[:, support] @ weights - rhs
    assert np.max(np.abs(residual)) < MOMENT_TOL, residual
    return support, weights, {
        "solver": "scipy.optimize.linprog / HiGHS dual simplex",
        "status": int(result.status),
        "message": str(result.message),
        "iterations": int(result.nit),
        "objective": float(cost[support] @ weights),
        "active_count": int(support.size),
        "weight_sum": float(weights.sum()),
        "minimum_weight": float(weights.min()),
        "maximum_equality_residual": float(np.max(np.abs(residual))),
        "moment_residuals": residual[1:].tolist(),
    }


def oscillating_values(t: np.ndarray) -> np.ndarray:
    return np.vstack(
        [
            np.sin(t),
            np.cos(np.sqrt(2.0) * t),
            (1.0 + t / 100.0) * np.sin(np.sqrt(3.0) * t),
        ]
    )


def gaussian_experiment():
    center, sigma, half_width = 100.0, 6.0, 36.0
    t = np.linspace(center - half_width, center + half_width, 1801)
    values = oscillating_values(t)
    dense_weights = np.exp(-0.5 * ((t - center) / sigma) ** 2)
    # Trapezoidal endpoint weights; the common grid spacing cancels after
    # normalizing the probability weights.
    dense_weights[[0, -1]] *= 0.5
    dense_weights /= dense_weights.sum()
    target = values @ dense_weights
    support, weights, check = sparse_rule(
        values, target, ((t - center) / half_width) ** 2
    )
    omega = np.sqrt(3.0)
    exact_whole_line_mean = np.array(
        [
            np.exp(-sigma**2 / 2) * np.sin(center),
            np.exp(-sigma**2) * np.cos(np.sqrt(2.0) * center),
            np.exp(-3 * sigma**2 / 2)
            * (
                (1 + center / 100) * np.sin(omega * center)
                + sigma**2 * omega / 100 * np.cos(omega * center)
            ),
        ]
    )
    sparse_mean = values[:, support] @ weights
    assert np.max(np.abs(sparse_mean - target)) < MOMENT_TOL
    report = {
        "description": "Positive compression of a discretized truncated Gaussian mean",
        "observables": [
            "sin(t)",
            "cos(sqrt(2)*t)",
            "(1+t/100)*sin(sqrt(3)*t)",
        ],
        "center": center,
        "standard_deviation": sigma,
        "sampled_window": [float(t[0]), float(t[-1])],
        "dense_node_count": int(t.size),
        "dense_target_mean": target.tolist(),
        "whole_real_line_gaussian_mean_analytic_formula": exact_whole_line_mean.tolist(),
        "sampled_minus_whole_line_mean": (target - exact_whole_line_mean).tolist(),
        "sparse_nodes": t[support].tolist(),
        "sparse_weights": weights.tolist(),
        "observable_values_at_sparse_nodes": values[:, support].T.tolist(),
        "sparse_mean": sparse_mean.tolist(),
        "maximum_absolute_sparse_mean": float(np.max(np.abs(sparse_mean))),
        "verification": check,
        "interpretation": (
            "Compression preserves the sampled finite mean. The comparison with the "
            "whole-line Gaussian uses its explicit analytic mean, but no certified "
            "quadrature error is claimed."
        ),
    }
    span = max(4.0, float(np.ptp(t[support])))
    plot_t = np.linspace(t[support].min() - 0.75 * span, t[support].max() + 0.75 * span, 1201)
    return report, (plot_t, oscillating_values(plot_t), t[support], values[:, support], weights)


def von_mangoldt_sieve(limit: int):
    is_prime = np.ones(limit + 1, dtype=bool)
    is_prime[:2] = False
    for p in range(2, math.isqrt(limit) + 1):
        if is_prime[p]:
            is_prime[p * p :: p] = False
    primes = np.flatnonzero(is_prime)
    mangoldt = np.zeros(limit + 1, dtype=float)
    for p in primes:
        power = int(p)
        log_p = math.log(int(p))
        while power <= limit:
            mangoldt[power] = log_p
            power *= int(p)
    # Independent checks of small values by trial factorization: in
    # particular this detects an accidental omission of proper prime powers.
    for n in range(2, 201):
        remainder, prime_factors, trial = n, [], 2
        while trial * trial <= remainder:
            if remainder % trial == 0:
                prime_factors.append(trial)
                while remainder % trial == 0:
                    remainder //= trial
            trial += 1
        if remainder > 1:
            prime_factors.append(remainder)
        expected = math.log(prime_factors[0]) if len(prime_factors) == 1 else 0.0
        assert abs(mangoldt[n] - expected) < 1e-14
    assert abs(mangoldt[:11].sum() - math.log(2520)) < 1e-13
    return mangoldt, int(primes.size)


def prime_experiment():
    limit, center = 1_000_000, 250_000
    candidate_x = np.unique(np.rint(np.geomspace(5000, limit, 5001)).astype(np.int64))
    mangoldt, prime_count = von_mangoldt_sieve(limit)
    indices = np.arange(limit + 1)
    classes = [(3, 1), (3, 2), (4, 1)]
    cumulative = []
    for q, residue in classes:
        terms = mangoldt.copy()
        terms[indices % q != residue] = 0.0
        cumulative.append(np.cumsum(terms))
    # Exact small-x identities for these residue classes.
    for cumulative_sum, expected in zip(cumulative, [math.log(14), math.log(20), math.log(15)]):
        assert abs(cumulative_sum[10] - expected) < 1e-13

    def values_at(x):
        # phi(3)=phi(4)=2. All prime powers n=p^k are included via Lambda(n).
        return np.vstack([(s[x] - x / 2.0) / np.sqrt(x) for s in cumulative])

    values = values_at(candidate_x)
    target = np.zeros(3)
    support, weights, check = sparse_rule(
        values, target, (np.log(candidate_x) - np.log(center)) ** 2
    )
    nodes = candidate_x[support]
    sparse_mean = values[:, support] @ weights
    assert np.max(np.abs(sparse_mean)) < MOMENT_TOL
    report = {
        "description": "Common positive cancellation for three actual normalized prime-power counting errors",
        "sieve_limit": limit,
        "sieved_prime_count": prime_count,
        "candidate_range": [int(candidate_x[0]), int(candidate_x[-1])],
        "candidate_count": int(candidate_x.size),
        "objective_center": center,
        "objective": "Minimize weighted squared distance of log(x) from log(250000)",
        "residue_classes": [{"q": q, "a": a, "phi_q": 2} for q, a in classes],
        "definition": "E_(q,a)(x) = [sum_(n<=x,n=a mod q) Lambda(n) - x/phi(q)]/sqrt(x)",
        "central_zero_biases": [0.0, 0.0, 0.0],
        "central_bias_note": (
            "These particular characters have no real zero at 1/2: the nonprincipal "
            "L-series modulo 3 and 4 are positive for real s>0 when paired into "
            "successive terms, and zeta(1/2) is nonzero. The finite calculation "
            "itself only uses the displayed psi-error definition."
        ),
        "sparse_cutoffs": nodes.tolist(),
        "sparse_weights": weights.tolist(),
        "observable_values_at_sparse_cutoffs": values[:, support].T.tolist(),
        "weighted_errors": sparse_mean.tolist(),
        "maximum_absolute_weighted_error": float(np.max(np.abs(sparse_mean))),
        "selected_window_ratio": float(nodes.max() / nodes.min()),
        "candidate_error_ranges": [[float(row.min()), float(row.max())] for row in values],
        "verification": check,
        "interpretation": (
            "A finite floating-point feasibility computation for this one set of cutoffs. "
            "It does not prove any asymptotic bound or assert uniformity in the modulus."
        ),
    }
    span = int(nodes.max() - nodes.min())
    lo, hi = max(1, int(nodes.min() - 0.55 * span)), min(limit, int(nodes.max() + 0.55 * span))
    plot_x = np.unique(np.rint(np.linspace(lo, hi, 1401)).astype(np.int64))
    return report, (plot_x, values_at(plot_x), nodes, values[:, support], weights)


def draw_figure(gaussian, prime, gaussian_plot, prime_plot, destination: Path):
    ink, muted = "#173C46", "#53656D"
    colors = ["#176B87", "#C56C28", "#62803D"]
    bar_colors = ["#8CB4C4", "#6096AA", "#39788F", "#1A5469"]
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10,
            "axes.labelcolor": ink,
            "text.color": ink,
            "axes.edgecolor": "#BAC8CC",
            "xtick.color": muted,
            "ytick.color": muted,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "pdf.fonttype": 42,
            "pdf.compression": 9,
        }
    )
    fig, axes = plt.subplots(
        2, 2, figsize=(12.6, 7.9),
        gridspec_kw={"height_ratios": [3.0, 1.45], "hspace": 0.43, "wspace": 0.23},
    )
    fig.subplots_adjust(top=0.79, bottom=0.18, left=0.07, right=0.98)
    fig.text(0.07, 0.95, "One positive average balances three signals", fontsize=20, weight="bold", color=ink)
    fig.text(0.07, 0.91, "Two reproducible numerical illustrations  |  Nonnegative weights sum to one", fontsize=11, color=muted)

    def plot_top(ax, payload, labels, title, xlabel, integer_axis=False):
        x, y, nodes, node_values, _ = payload
        for color, row, label in zip(colors, y, labels):
            ax.plot(x, row, color=color, lw=1.25, alpha=0.92, label=label)
        ax.axhline(0, color="#84969D", lw=0.9, ls=(0, (4, 3)), zorder=0)
        for node in nodes:
            ax.axvline(node, color="#C4CDD1", lw=0.8, ls=":", zorder=0)
        for j, color in enumerate(colors):
            ax.scatter(nodes, node_values[j], s=28, color=color, edgecolors="white", linewidth=0.7, zorder=5)
        ax.set_title(title, loc="left", fontweight="bold", fontsize=12, pad=29)
        ax.set_xlabel(xlabel, labelpad=7)
        ax.set_ylabel("Observable value")
        ax.grid(axis="y", color="#E7ECEE", lw=0.65)
        ax.set_xlim(x[0], x[-1])
        ax.xaxis.set_major_locator(MaxNLocator(5))
        if integer_axis:
            ax.xaxis.set_major_formatter(FuncFormatter(lambda x, pos: f"{x / 1000:.0f}k"))
        ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.005), frameon=False, fontsize=8.3, ncol=3, handlelength=1.5)

    plot_top(
        axes[0, 0], gaussian_plot,
        [r"$\sin t$", r"$\cos(\sqrt{2}t)$", r"$(1+t/100)\sin(\sqrt{3}t)$"],
        "A  |  A sampled Gaussian mean", r"Sampling location $t$ (detail of the full window)",
    )
    plot_top(
        axes[0, 1], prime_plot,
        [r"$q=3,\ a=1$", r"$q=3,\ a=2$", r"$q=4,\ a=1$"],
        "B  |  Actual prime-power counting errors", r"Cutoff $x$ (detail of the candidate range)", True,
    )

    def plot_weights(ax, nodes, weights, integer_labels=False):
        places = np.arange(len(nodes))
        ax.bar(places, weights, width=0.58, color=bar_colors[: len(nodes)], zorder=3)
        ax.set_ylim(0, max(0.5, float(max(weights)) * 1.32))
        ax.set_xticks(places, [f"{int(x):,}" if integer_labels else f"{x:.2f}" for x in nodes])
        ax.set_ylabel("Positive weight")
        ax.set_xlabel("Selected cutoff" if integer_labels else "Selected location")
        ax.yaxis.set_major_locator(MaxNLocator(3))
        ax.grid(axis="y", color="#E7ECEE", lw=0.65, zorder=0)
        for i, w in enumerate(weights):
            ax.text(i, w + 0.012, f"{w:.4f}", ha="center", va="bottom", fontsize=9, color=ink)

    plot_weights(axes[1, 0], gaussian_plot[2], gaussian_plot[4])
    plot_weights(axes[1, 1], prime_plot[2], prime_plot[4], True)
    left_note = (
        f"{gaussian['dense_node_count']:,} sampled nodes compressed to 4; "
        f"moment mismatch < {MOMENT_TOL:.0e}."
    )
    right_note = (
        f"{prime['candidate_count']:,} candidate cutoffs; three weighted errors "
        f"each < {MOMENT_TOL:.0e}."
    )
    fig.text(0.07, 0.078, left_note, fontsize=9, color=muted)
    fig.text(0.55, 0.078, right_note, fontsize=9, color=muted)
    fig.text(0.07, 0.038, "Finite floating-point calculations illustrate the construction; they are not a proof of the theorem or of RH/GRH.", fontsize=9, color=muted)
    fig.savefig(
        destination,
        metadata={
            "Title": "Sparse positive balancing: two numerical illustrations",
            "Author": "OpenAI",
            "Subject": "Reproducible finite computations, not a proof",
            "CreationDate": None,
            "ModDate": None,
        },
    )
    plt.close(fig)


def main():
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    FIGURE_DIR.mkdir(parents=True, exist_ok=True)
    gaussian, gaussian_plot = gaussian_experiment()
    prime, prime_plot = prime_experiment()
    figure_path = FIGURE_DIR / "positive_balance_demo.pdf"
    draw_figure(gaussian, prime, gaussian_plot, prime_plot, figure_path)
    report = {
        "status": "Both numerical demonstrations completed and all floating-point residual checks passed.",
        "scope": "Illustration only; no mathematical theorem is proved by these computations.",
        "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "software": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "matplotlib": matplotlib.__version__,
        },
        "residual_check_tolerance": MOMENT_TOL,
        "gaussian": gaussian,
        "primes": prime,
    }
    json_path = DATA_DIR / "numerical_demo.json"
    json_path.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps({
        "gaussian_nodes": gaussian["sparse_nodes"],
        "gaussian_weights": gaussian["sparse_weights"],
        "gaussian_max_moment_residual": gaussian["verification"]["maximum_equality_residual"],
        "prime_cutoffs": prime["sparse_cutoffs"],
        "prime_weights": prime["sparse_weights"],
        "prime_max_weighted_error": prime["maximum_absolute_weighted_error"],
        "json": str(json_path),
        "figure": str(figure_path),
    }, indent=2))


if __name__ == "__main__":
    main()

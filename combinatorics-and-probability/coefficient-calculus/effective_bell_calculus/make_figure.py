#!/usr/bin/env python3
"""Make the finite-certificate figure from exact Stirling coefficients.

Dependencies: Python 3, mpmath, matplotlib.
Run `python make_figure.py` to reproduce data.csv, defect_bounds.pdf,
and defect_bounds.png. The integer recurrence is exact. Logarithms and
activity sums are numerical (60 decimal digits by default), not interval
enclosures. No asymptotic expression is used to compute the actual gap.

Use `python make_figure.py --plot-only` to redraw the existing data without
repeating the integer calculation.
"""

import argparse
import csv
import json
from pathlib import Path
import time

import mpmath as mp
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


FIELDS = [
    "family", "n", "r", "N", "log_count", "log_D", "lambda_sum",
    "U", "V", "log_R", "log_gap", "epsilon", "critical_approximation",
    "gap_over_epsilon", "critical_over_epsilon",
]


def exact_diagonals(n, max_defect):
    """Return S(n,n-r) and c(n,n-r), 0<=r<=max_defect, as integers."""
    sets = [1] + [0] * max_defect
    cycles = [1] + [0] * max_defect
    for size in range(1, n + 1):
        for r in range(min(size, max_defect), 0, -1):
            sets[r] += (size - r) * sets[r - 1]
            cycles[r] += (size - 1) * cycles[r - 1]
    return {"sets": sets, "cycles": cycles}


def full_activities(n, r, family):
    """Sum every activity j=2,...,r using its exact-ratio recurrence."""
    N = n - 2 * r + 1
    b2 = mp.mpf(2 if family == "sets" else 4) / 3
    activity = b2 * r * (r - 1) / N
    total = mp.mpf(0)
    U = mp.mpf(0)
    V = mp.mpf(0)
    for j in range(2, r + 1):
        total += activity
        U += j * activity
        V += (j - 1) * activity
        if j < r:
            numerator = 2 * (r - j)
            if family == "cycles":
                numerator *= j + 1
            activity *= mp.mpf(numerator) / ((j + 2) * (N + j - 1))
    return total, U, V, b2


def make_data(n, max_defect, step, digits):
    mp.mp.dps = digits
    exact = exact_diagonals(n, max_defect)
    rows = []
    for family in ("sets", "cycles"):
        for r in range(step, max_defect + 1, step):
            N = n - 2 * r + 1
            total, U, V, b2 = full_activities(n, r, family)
            log_count = mp.log(exact[family][r])
            log_D = (
                mp.loggamma(n + 1)
                - mp.loggamma(n - 2 * r + 1)
                - r * mp.log(2)
                - mp.loggamma(r + 1)
            )
            log_R = log_count - log_D
            gap = total - log_R
            epsilon = U**2 / (2 * r) + V**2 / (2 * (N + 1))
            critical = 2 * b2**2 * r**3 / n**2
            # Numerical consistency checks, not a substitute for the proof.
            if not (gap > 0 and gap <= epsilon):
                raise ArithmeticError(f"Unexpected numerical inequality at {family}, r={r}")
            values = {
                "family": family, "n": n, "r": r, "N": N,
                "log_count": log_count, "log_D": log_D,
                "lambda_sum": total, "U": U, "V": V,
                "log_R": log_R, "log_gap": gap, "epsilon": epsilon,
                "critical_approximation": critical,
                "gap_over_epsilon": gap / epsilon,
                "critical_over_epsilon": critical / epsilon,
            }
            rows.append({
                key: mp.nstr(value, digits - 10) if isinstance(value, mp.mpf) else value
                for key, value in values.items()
            })
    return rows


def plot_data(rows, output_directory, digits):
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "axes.titlesize": 11,
        "axes.labelsize": 10,
        "xtick.labelsize": 9,
        "ytick.labelsize": 9,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#777777",
        "axes.linewidth": 0.7,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "savefig.facecolor": "white",
    })
    blue, orange, gray = "#136F9D", "#C96516", "#41464C"
    fig, axes = plt.subplots(1, 2, figsize=(7.7, 4.05), sharex=True, sharey=True)
    fig.subplots_adjust(left=0.105, right=0.985, top=0.84, bottom=0.255, wspace=0.13)
    n = int(rows[0]["n"])
    fig.suptitle("Finite collision bounds", x=0.105, y=0.985, ha="left",
                 fontsize=13, fontweight="bold")
    fig.text(0.105, 0.905,
             f"n = {n:,}; all curves are divided by the simple certificate " + r"$\varepsilon$",
             ha="left", fontsize=9.5, color="#505050")
    all_actual = [float(row["gap_over_epsilon"]) for row in rows]
    all_critical = [float(row["critical_over_epsilon"]) for row in rows]
    lower = min(all_actual + all_critical + [1.0]) - 0.045
    upper = max(all_actual + all_critical + [1.0]) + 0.045
    titles = {"sets": "Set partitions", "cycles": "Permutations by cycles"}
    last_values = {}
    for ax, family in zip(axes, ("sets", "cycles")):
        selected = [row for row in rows if row["family"] == family]
        x = [int(row["r"]) for row in selected]
        actual = [float(row["gap_over_epsilon"]) for row in selected]
        critical = [float(row["critical_over_epsilon"]) for row in selected]
        ax.fill_between(x, actual, 1, color=blue, alpha=0.08, linewidth=0)
        actual_line, = ax.plot(x, actual, color=blue, linewidth=2.0,
                               label="Log gap from exact counts")
        bound_line = ax.axhline(1, color=gray, linewidth=1.25, linestyle=(0, (2, 2)),
                                label=r"Upper certificate $\varepsilon$")
        critical_line, = ax.plot(x, critical, color=orange, linewidth=1.6,
                                 linestyle=(0, (5, 2.5)), label="Critical approximation")
        ax.scatter([x[-1]], [actual[-1]], color=blue, s=16, zorder=5)
        ax.set_title(titles[family], pad=10, fontweight="medium")
        ax.set_xlabel(r"Defect $r$")
        ax.set_xlim(0, max(x) + 5)
        ax.set_ylim(lower, upper)
        ax.grid(axis="y", color="#E4E7EA", linewidth=0.6)
        ax.set_axisbelow(True)
        last = selected[-1]
        last_values[family] = {
            key: last[key]
            for key in ("r", "log_gap", "epsilon", "critical_approximation", "gap_over_epsilon")
        }
        ax.text(0.98, 0.95,
                r"$\varepsilon(" + str(x[-1]) + r") = " + f"{float(last['epsilon']):.3f}" + r"$",
                transform=ax.transAxes, ha="right", va="top", fontsize=9, color="#505050")
    axes[0].set_ylabel(r"Value divided by $\varepsilon$")
    fig.legend(handles=[actual_line, bound_line, critical_line], loc="lower center",
               bbox_to_anchor=(0.53, 0.075), ncol=3, frameon=False, fontsize=9,
               handlelength=2.7, columnspacing=1.4)
    fig.text(0.105, 0.035,
             f"Numerical illustration: exact integer counts and {digits}-digit evaluation; not an interval enclosure.",
             fontsize=8, color="#666666", ha="left")
    fig.savefig(output_directory / "defect_bounds.pdf",
                metadata={"Title": "Finite collision certificate for Stirling diagonals",
                          "Creator": "make_figure.py", "CreationDate": None})
    fig.savefig(output_directory / "defect_bounds.png", dpi=250)
    plt.close(fig)
    return last_values


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=10000)
    parser.add_argument("--max-defect", type=int, default=400)
    parser.add_argument("--step", type=int, default=5)
    parser.add_argument("--digits", type=int, default=60)
    parser.add_argument("--plot-only", action="store_true")
    parser.add_argument("--output-directory", type=Path, default=Path(__file__).parent)
    args = parser.parse_args()
    if args.n < 2 * args.max_defect or args.step < 2 or args.digits < 40:
        parser.error("Require n >= 2*max-defect, step >= 2, and digits >= 40")
    args.output_directory.mkdir(parents=True, exist_ok=True)
    csv_path = args.output_directory / "data.csv"
    started = time.perf_counter()
    if args.plot_only:
        with csv_path.open(newline="", encoding="utf-8") as source:
            rows = list(csv.DictReader(source))
    else:
        rows = make_data(args.n, args.max_defect, args.step, args.digits)
        with csv_path.open("w", newline="", encoding="utf-8") as target:
            writer = csv.DictWriter(target, fieldnames=FIELDS)
            writer.writeheader()
            writer.writerows(rows)
    last_values = plot_data(rows, args.output_directory, args.digits)
    print(json.dumps({
        "data_rows": len(rows), "decimal_digits": args.digits,
        "elapsed_seconds": round(time.perf_counter() - started, 2),
        "last_values": last_values,
        "outputs": ["defect_bounds.pdf", "defect_bounds.png", "data.csv"],
        "scope": "Exact integer coefficients; subsequent evaluations numerical, not rigorous intervals.",
    }, indent=2))


if __name__ == "__main__":
    main()

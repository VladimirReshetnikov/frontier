#!/usr/bin/env python3
"""Plot exact limiting formulas from the paper; these are not simulations."""
from pathlib import Path
import math
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def gamma(q, n):
    return math.prod(1.0 - q ** (-j) for j in range(1, n + 1))


def pi(q, u, r):
    if r < max(0, -u):
        return 0.0
    return gamma(q, 160) * q ** (-r * (r + u)) / (gamma(q, r) * gamma(q, r + u))


def main():
    output = Path(__file__).resolve().parents[1] / "figures"
    output.mkdir(exist_ok=True)
    plt.rcParams.update({"font.size": 11, "axes.spines.top": False,
                         "axes.spines.right": False, "pdf.fonttype": 42})
    fig, axes = plt.subplots(1, 2, figsize=(8.4, 3.25), layout="constrained")
    colors = ["#196b96", "#ca6d31", "#44865f"]
    offsets = list(range(-6, 7))
    for q, color in zip([2, 3, 4], colors):
        values = [gamma(q, 160) / gamma(q, abs(u)) for u in offsets]
        axes[0].plot(offsets, values, "o-", color=color, linewidth=1.8,
                     markersize=4, label=fr"$q={q}$")
    axes[0].set(xlabel=r"Offset $u=N-D$", ylabel="Limiting maximum-rank probability",
                ylim=(0.20, 1.025), xticks=range(-6, 7, 2),
                title="A. Maximum-rank profile")
    axes[0].legend(frameon=False, loc="lower left")
    axes[0].grid(axis="y", color="#dddddd", linewidth=0.6)

    defects = list(range(5))
    values = [pi(2, 0, r) for r in defects]
    axes[1].bar(defects, values, color=colors[0], width=0.65)
    axes[1].set_yscale("log")
    axes[1].set(xlabel=r"Defect $r=D-\mathrm{rank}$", ylabel="Limiting probability (log scale)",
                ylim=(1e-5, 1.2), xticks=defects,
                title=r"B. Binary defect law at $N=D$")
    for r, value in zip(defects, values):
        axes[1].text(r, value * 1.22, f"{value:.4g}", ha="center", fontsize=9)
    axes[1].grid(axis="y", color="#dddddd", linewidth=0.6, which="major")
    axes[1].set_axisbelow(True)
    fig.savefig(output / "limiting_laws.pdf", metadata={"Title": "Exact limiting rank laws"})
    fig.savefig(output / "limiting_laws.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()

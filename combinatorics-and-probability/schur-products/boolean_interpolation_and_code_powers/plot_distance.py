"""Regenerate the vector figure for the cube of a random binary linear code."""
from math import log2
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def entropy(p):
    if p == 0:
        return 0.0
    return -p * log2(p) - (1-p) * log2(1-p)


def main():
    weight = [i / 1000 for i in range(501)]
    rate = [1 - entropy(p) for p in weight]
    cap = 1 / 8
    transition = 1 - entropy(cap)
    plt.rcParams.update({"font.size": 9, "pdf.fonttype": 42})
    fig, ax = plt.subplots(figsize=(5.9, 2.5), layout="constrained")
    ax.plot(rate, weight, color="#667888", ls="--", lw=1.5,
            label="Gilbert–Varshamov distance")
    ax.plot(rate, [min(p, cap) for p in weight], color="#00655e", lw=2.7,
            label="Distance of the cube")
    ax.scatter([transition], [cap], s=28, color="#00655e", zorder=4)
    ax.annotate("transition at 0.45644", xy=(transition, cap),
                xytext=(0.49, 0.28), arrowprops={"arrowstyle": "-", "color": "#465666"},
                fontsize=8, color="#283947")
    ax.set(xlim=(0, 1), ylim=(0, 0.51), xlabel="Rate of the cubed code",
           ylabel="Relative minimum distance")
    ax.set_yticks([0, .125, .25, .375, .5], labels=["0", "1/8", "1/4", "3/8", "1/2"])
    ax.grid(axis="y", alpha=.18)
    ax.spines[["right", "top"]].set_visible(False)
    ax.legend(loc="upper right", frameon=False, fontsize=8)
    fig.savefig(Path(__file__).with_name("cube_distance.pdf"))
    plt.close(fig)


if __name__ == "__main__":
    main()

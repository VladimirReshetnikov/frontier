"""Generate the vector figure for the binary Schur-power distance theorem."""
from math import log2
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def entropy(delta):
    if delta == 0:
        return 0.0
    return -delta * log2(delta) - (1 - delta) * log2(1 - delta)


def draw():
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 9, "pdf.fonttype": 42,
        "axes.labelsize": 10, "axes.linewidth": 0.75,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.edgecolor": "#586775", "xtick.color": "#384959", "ytick.color": "#384959",
    })
    fig, ax = plt.subplots(figsize=(6.35, 2.98))
    fig.subplots_adjust(left=.13, right=.975, bottom=.17, top=.97)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, .307)
    ax.set_xticks(np.arange(0, 1.01, .2), ["0", "0.2", "0.4", "0.6", "0.8", "1"])
    ax.set_yticks([0, .0625, .125, .1875, .25], ["0", "1/16", "1/8", "3/16", "1/4"])
    ax.set_xlabel("Rate  $R$")
    ax.set_ylabel("Relative minimum distance")
    ax.grid(axis="y", color="#D9DFE4", linewidth=.6)
    ax.set_axisbelow(True)
    # Parameterizing by distance gives the inverse entropy curve without a root finder.
    for lower, upper, linestyle, color, width in [
        (0, .25, "-", "#1D3444", 2.0), (.25, .31, (0, (2.0, 2.0)), "#8997A0", 1.15)
    ]:
        distances = np.linspace(lower, upper, 801)
        rates = np.array([1 - entropy(delta) for delta in distances])
        ax.plot(rates, distances, color=color, linestyle=linestyle, linewidth=width)
    for degree, color in [(2, "#9B5022"), (3, "#216B75"), (4, "#784E83")]:
        distance = 2 ** (-degree)
        rate = 1 - entropy(distance)
        ax.hlines(distance, 0, rate, color=color, linewidth=2.4)
        ax.plot(rate, distance, "o", ms=4.4, color=color, zorder=4)
        ax.annotate(f"$s={degree}$", (.018, distance), xytext=(0, 4),
                    textcoords="offset points", color=color, va="bottom")
        ax.annotate(f"{rate:.3f}", (rate, distance), xytext=(5.5, 4),
                    textcoords="offset points", color=color, va="bottom", fontsize=8)
    ax.annotate(r"$H_2^{-1}(1-R)$", xy=(.79, .033), xytext=(.76, .106),
                ha="center", color="#1D3444",
                arrowprops={"arrowstyle": "-", "lw": .8, "color": "#586775"})
    out = Path(__file__).with_name("binary_distance.pdf")
    fig.savefig(out, metadata={"Title": "Relative minimum distance of binary Schur powers"})
    plt.close(fig)


if __name__ == "__main__":
    draw()

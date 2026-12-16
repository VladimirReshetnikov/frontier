"""Rebuild the binary Schur-power distance phase diagram next to this script."""
from math import log2
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import FixedLocator, FormatStrFormatter


def binary_entropy(x):
    if x == 0 or x == 1:
        return 0.0
    return -x * log2(x) - (1 - x) * log2(1 - x)


def rate(delta):
    return 1 - binary_entropy(delta)


def gv_segment(ax, low, high, **style):
    # Parametrization by distance gives the GV curve R = 1 - h_2(delta)
    # directly, avoiding an approximate inverse.
    distance = np.linspace(low, high, 501)
    ax.plot([rate(value) for value in distance], distance, **style)


def main():
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9,
        "mathtext.fontset": "dejavusans",
        "pdf.fonttype": 42,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#889199",
        "axes.linewidth": 0.65,
        "xtick.color": "#34414a",
        "ytick.color": "#34414a",
    })
    blue, red, ink = "#145781", "#ae4630", "#27333c"
    square, cube = 1 / 4, 1 / 8
    r_square, r_cube = rate(square), rate(cube)
    assert abs(r_square - 0.18872187554) < 1e-10
    assert abs(r_cube - 0.45643555680) < 1e-10

    fig, ax = plt.subplots(figsize=(6.05, 2.85))
    fig.subplots_adjust(left=.115, bottom=.201, top=.958, right=.975)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, .35)
    ax.tick_params(length=3, width=.65)
    ax.xaxis.set_major_locator(FixedLocator(np.linspace(0, 1, 6)))
    ax.xaxis.set_major_formatter(FormatStrFormatter("%g"))
    ax.set_yticks([0, 1 / 8, 1 / 4], ["0", "1/8", "1/4"])
    ax.set_xlabel(r"Rate $R$ of the Schur power", labelpad=5)
    ax.set_ylabel("Relative minimum distance", labelpad=5)

    # Distinguish the plateau for each degree, then indicate the part on
    # which both powers have the same distance.
    for plateau, transition, color in [(square, r_square, blue),
                                        (cube, r_cube, red)]:
        ax.vlines(transition, 0, plateau, linewidth=.8, color=color,
                  linestyle=(0, (1.8, 2.5)), alpha=.6)
        ax.plot([0, transition], [plateau, plateau], color=color,
                linewidth=2.6, solid_capstyle="butt")
    gv_segment(ax, cube, square, color=blue, linewidth=2.6)
    gv_segment(ax, 0, cube, color=ink, linewidth=2.6)
    for plateau, transition, color in [(square, r_square, blue),
                                        (cube, r_cube, red)]:
        ax.scatter([transition], [plateau], s=26, color=color,
                   edgecolors="white", linewidths=.8, zorder=5)
    ax.text(.02, square + .012, r"Square  $d=2$", color=blue,
            fontsize=9.3, va="bottom")
    ax.text(.02, cube + .011, r"Cube  $d=3$", color=red,
            fontsize=9.3, va="bottom")
    ax.text(r_square + .012, square + .001, r"$R_2=0.1887$", color=blue,
            fontsize=8.5, va="bottom")
    ax.text(r_cube + .015, cube + .005, r"$R_3=0.4564$", color=red,
            fontsize=8.5, va="bottom")
    text_at = (.73, .192)
    ax.annotate("Both follow the\nGilbert–Varshamov curve",
                xy=(rate(.063), .063), xytext=text_at, ha="center",
                va="center", color=ink, fontsize=8.75, linespacing=1.25,
                arrowprops=dict(arrowstyle="-", color=ink, lw=.7,
                                shrinkA=3, shrinkB=3))
    fig.savefig(Path(__file__).resolve().with_name("phase_diagram.pdf"),
                metadata={"Title": "Binary Schur-power distance at fixed rate",
                          "CreationDate": None, "ModDate": None})
    plt.close(fig)


if __name__ == "__main__":
    main()

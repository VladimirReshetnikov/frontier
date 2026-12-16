#!/usr/bin/env python3
"""Reproduce the two-panel PDF using Matplotlib and the exact sign checker."""
import argparse
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from check_quadratic import half_coefficients, negative


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", nargs="?", default="three-peaks.pdf")
    args = parser.parse_args()
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 8, "mathtext.fontset": "dejavusans",
        "axes.linewidth": .5, "axes.edgecolor": "#8796a0", "xtick.color": "#334957",
        "ytick.color": "#334957", "text.color": "#233e4b", "axes.labelcolor": "#233e4b",
        "pdf.fonttype": 42, "xtick.major.width": .5, "ytick.major.width": .5,
        "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    })
    fig, (modulus, signs) = plt.subplots(1, 2, figsize=(6.4, 2.05),
                                       gridspec_kw={"width_ratios": [1, 1.12]})
    fig.subplots_adjust(left=.082, right=.985, bottom=.23, top=.79, wspace=.29)
    c = 4*math.sqrt(2)-5
    theta = math.acos(2*math.sqrt(2)-3)
    x = [-1 + i/1000 for i in range(2001)]
    y = [(1+math.cos(math.pi*t))*abs(math.cos(math.pi*t)-c)/(2*(1-c))
         for t in x]
    modulus.axhline(1, color="#a2afb6", lw=.7, ls=(0, (2, 3)))
    modulus.plot(x, y, color="#164f72", lw=1.65)
    modulus.scatter([-theta/math.pi, 0, theta/math.pi], [1, 1, 1], s=16,
                    facecolor="white", edgecolor="#164f72", lw=1, zorder=4)
    modulus.set(xlim=(-1.04, 1.04), ylim=(-.01, 1.085),
                xticks=[-1, -.5, 0, .5, 1], yticks=[0, .5, 1],
                xlabel=r"Angle $t/\pi$", ylabel=r"$|P(e^{it})|\,/\,P(1)$")
    modulus.set_title("A   Critical modulus", loc="left", fontweight="bold",
                      fontsize=9, pad=9)
    for j in range(3):
        degree = 160+j
        left = list(half_coefficients(40, 80+j))
        full = left + (left[-2::-1] if degree % 2 == 0 else left[::-1])
        assert len(full) == degree + 1 and (0, 0) not in full
        negative_offsets, positive_offsets = [], []
        for k, pair in enumerate(full):
            offset = k - degree/2
            if negative(*pair):
                assert abs(offset) <= 30
                negative_offsets.append(offset)
            elif abs(offset) <= 30:
                positive_offsets.append(offset)
        baseline = 2-j
        signs.scatter(positive_offsets, [baseline]*len(positive_offsets),
                      s=4, color="#8198a4", linewidths=0, clip_on=False)
        signs.vlines(negative_offsets, baseline-.18, baseline+.18,
                     color="#a63e28", linewidth=1.25)
    signs.set(xlim=(-31, 31), ylim=(-.48, 2.54), xticks=[-30, -15, 0, 15, 30],
              yticks=[0, 1, 2], yticklabels=[r"$j=2$", r"$j=1$", r"$j=0$"],
              xlabel=r"Offset from the middle coefficient, $k-D/2$")
    signs.tick_params(axis="y", length=0, pad=3)
    signs.set_title(r"B   Coefficient signs at $m=40$", loc="left",
                    fontweight="bold", fontsize=9, pad=9)
    for ax in (modulus, signs):
        ax.spines[["top", "right"]].set_visible(False)
    signs.spines["left"].set_visible(False)
    fig.savefig(Path(args.output), metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


if __name__ == "__main__":
    main()

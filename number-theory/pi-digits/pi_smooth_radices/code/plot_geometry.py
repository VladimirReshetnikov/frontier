#!/usr/bin/env python3
"""Draw the exact schematic comparing disjoint and overlapping windows.

The geometry is normalized by block length m.  It depicts the asymptotic
ratios r=3 and gamma=1/5; it is not a measurement of a finite digit sample.
Run from any directory: python3 path/to/code/plot_geometry.py
Outputs are written to the sibling figures directory.
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Rectangle


INK = "#18334B"
ACCENT = "#246B7B"
WINDOW = "#E1EEF0"
PREFIX = "#D9A37A"
PREFIX_EDGE = "#A56336"
MUTED = "#637381"
GUIDE = "#D8DFE3"


def span_bracket(ax, left, right, label):
    y = -0.53
    ax.plot([left, right], [y, y], color=INK, lw=1.25, clip_on=False)
    ax.plot([left, left], [y - 0.065, y + 0.065], color=INK, lw=1.25)
    ax.plot([right, right], [y - 0.065, y + 0.065], color=INK, lw=1.25)
    ax.text((left + right) / 2, y - 0.16, label,
            ha="center", va="top", fontsize=11.5, color=INK)


def draw_panel(ax, starts, dense, title, span):
    height = 0.47
    ys = [2.25, 1.43, 0.61]
    ax.set_xlim(-0.20, 3.14)
    ax.set_ylim(-0.98, 3.36)
    for side in ("left", "right", "top"):
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_position(("data", 0.0))
    ax.spines["bottom"].set_color(MUTED)
    ax.spines["bottom"].set_linewidth(0.9)
    ax.set_yticks([])
    ticks = [0, 0.2, 0.4, 0.6, 1.0, 1.4, 2.0, 3.0] if dense else [0, 1, 2, 3]
    ax.set_xticks(ticks)
    ax.set_xticklabels([f"{x:g}" for x in ticks], fontsize=10, color=MUTED)
    ax.tick_params(axis="x", direction="out", length=3.5, color=MUTED, pad=5)
    ax.text(-0.18, 3.22, title, ha="left", va="top",
            fontsize=12.2, fontweight="bold", color=INK)

    for j, (start, y) in enumerate(zip(starts, ys)):
        ax.text(-0.095, y + height / 2, rf"$W_{j}$", ha="right", va="center",
                fontsize=13, color=INK)
        ax.plot([start, start], [0.05, y - 0.055], lw=0.75,
                ls=(0, (2.2, 2.2)), color=GUIDE, zorder=0)
        ax.add_patch(Rectangle((start, y), 1, height, facecolor=WINDOW,
                               edgecolor=ACCENT, linewidth=1.25, zorder=2))
        if dense:
            ax.add_patch(Rectangle((start, y), 0.2, height,
                                   facecolor=PREFIX, edgecolor=PREFIX_EDGE,
                                   linewidth=1.1, hatch="//", zorder=3))
            ax.text(start + 0.1, y + height / 2, "$g$", ha="center", va="center",
                    fontsize=12.5, color=INK, zorder=4,
                    bbox={"facecolor": PREFIX, "edgecolor": "none", "pad": 0.35})
        ax.text(start + (0.60 if dense else 0.50), y + height / 2,
                "$m$", ha="center", va="center", fontsize=12.5, color=ACCENT)

    span_bracket(ax, 0, span, rf"Source span: ${span:g}m$")


def main():
    destination = Path(__file__).resolve().parents[1] / "figures"
    destination.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "mathtext.fontset": "dejavusans",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "savefig.facecolor": "white",
        "figure.facecolor": "white",
    })
    fig, axes = plt.subplots(2, 1, figsize=(8.6, 6.5))
    fig.subplots_adjust(left=0.075, right=0.975, top=0.925,
                        bottom=0.12, hspace=0.12)
    fig.text(0.075, 0.975,
             r"Three windows: $r=3$, $\gamma=1/5$, $g/m=1/5$",
             ha="left", va="top", fontsize=13.0, color=INK)
    draw_panel(axes[0], [0, 1, 2], False,
               "A   Disjoint digit windows", 3)
    draw_panel(axes[1], [0, 0.2, 0.4], True,
               "B   Overlapping windows; disjoint coefficient-support prefixes", 1.4)
    fig.text(0.975, 0.105, "Position / m", ha="right", va="top",
             fontsize=10.5, color=MUTED)
    handles = [
        Patch(facecolor=WINDOW, edgecolor=ACCENT, linewidth=1.2,
              label="Full digit window (length m)"),
        Patch(facecolor=PREFIX, edgecolor=PREFIX_EDGE, linewidth=1.1,
              hatch="//", label="Coefficient-support prefix (length g)"),
    ]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 0.018),
               ncol=2, frameon=False, fontsize=10.2,
               handlelength=1.8, columnspacing=2.0, labelcolor=INK)
    pdf = destination / "overlap_geometry.pdf"
    png = destination / "overlap_geometry.png"
    fig.savefig(pdf, bbox_inches="tight", pad_inches=0.12,
                metadata={"Title": "Disjoint and overlapping block geometry",
                          "Subject": "Exact normalized schematic; no empirical data"})
    fig.savefig(png, dpi=220, bbox_inches="tight", pad_inches=0.12)
    plt.close(fig)
    print(pdf)
    print(png)


if __name__ == "__main__":
    main()

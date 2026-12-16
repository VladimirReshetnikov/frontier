"""Draw the spherical charged-shell interference diagram using Matplotlib."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyArrowPatch


def shell_offset(t):
    """A smooth split and return with |dr/dt| <= 0.90 in flat chart units."""
    u = np.clip(np.minimum((t - 0.85) / 3.4, (11.35 - t) / 3.4), 0.0, 1.0)
    return 2.04 * u**2 * (3.0 - 2.0 * u)


def main():
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "mathtext.fontset": "stix",
        "pdf.fonttype": 42,
        "font.size": 9.5,
        "hatch.linewidth": 0.35,
    })
    fig, ax = plt.subplots(figsize=(6.35, 3.35))
    fig.subplots_adjust(left=0.028, right=0.996, bottom=0.04, top=0.982)
    ax.set(xlim=(-0.40, 10.35), ylim=(-1.05, 12.06))
    ax.axis("off")
    ink, muted = "#243845", "#50616A"
    teal, rust = "#006967", "#9F442E"
    t = np.linspace(0.85, 11.35, 650)
    center = 5.10
    inner, outer = center - shell_offset(t), center + shell_offset(t)
    ax.fill_betweenx(t, inner, outer, facecolor="#EBF2F1", edgecolor="#CFDCD9",
                     hatch="///", linewidth=0.0, zorder=0)

    for side, curve, color in ((-1, inner, teal), (1, outer, rust)):
        ax.plot(curve, t, color=color, linewidth=2.15, solid_capstyle="round")
        for a, b in ((2.32, 2.85), (8.99, 9.51)):
            start = (center + side * shell_offset(a), a)
            end = (center + side * shell_offset(b), b)
            ax.add_patch(FancyArrowPatch(start, end, arrowstyle="-|>",
                                        mutation_scale=12.3, linewidth=1.05,
                                        color=color, zorder=4, shrinkA=0, shrinkB=0))

    origin = (0.37, 0.22)
    for endpoint in ((10.07, 0.22), (0.37, 11.82)):
        ax.add_patch(FancyArrowPatch(origin, endpoint, arrowstyle="-|>",
                                    mutation_scale=9.1, linewidth=0.85, color=muted))
    ax.text(10.00, -0.30, r"Areal radius $r$", ha="right", va="center", color=ink)
    ax.text(-0.10, 9.93, r"Time $t$", rotation=90, ha="center", va="center", color=ink)
    for val, label in ((0.85, "Split"), (11.35, "Recombine")):
        ax.plot(center, val, marker="o", markersize=4.7,
                mfc=ink, mec="white", mew=0.6, zorder=6)
        ax.text(center + 0.17, val, label, va="center", color=ink, fontsize=8.6)

    ax.text(2.74, 8.03, "Inner path", color=teal, va="center", ha="right", fontsize=9.4)
    ax.text(7.47, 8.03, "Outer path", color=rust, va="center", ha="left", fontsize=9.4)
    for x, flux in ((1.72, r"$Q$"), (8.65, r"$Q+q$")):
        ax.text(x, 5.83, "Both histories", ha="center", va="center", color=muted, fontsize=8.2)
        ax.text(x, 5.02, flux, ha="center", va="center", color=ink, fontsize=12.5)
    annotations = [
        (6.93, r"Inter-arm domain $B$", 9.3),
        (5.82, r"Inner path  $\longmapsto\,Q+q$", 8.9),
        (4.97, r"Outer path  $\longmapsto\,Q$", 8.9),
    ]
    for y, label, size in annotations:
        ax.text(center, y, label, ha="center", va="center", color=ink, fontsize=size,
                bbox={"facecolor": "#EBF2F1", "edgecolor": "none", "pad": 1.9})
    fig.savefig(Path(__file__).with_suffix(".pdf"), metadata={
        "Title": "Electric flux on two histories of a spherical charged shell",
        "Subject": "Areal radius and time in a spherical orbit space",
        "CreationDate": None, "ModDate": None,
    })
    plt.close(fig)


if __name__ == "__main__":
    main()

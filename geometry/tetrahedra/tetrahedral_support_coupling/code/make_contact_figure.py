#!/usr/bin/env python3
"""Draw the exact illustrative minimum-value partition used in the paper.

The polygon and clipping intersections are rational. Floating-point values
are used only for plotting; this figure is not a proof computation.
"""
from fractions import Fraction as F
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Patch

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "figures"
OUT.mkdir(exist_ok=True)


def clip(poly, bound, keep_left):
    def inside(p):
        return p[0] <= bound if keep_left else p[0] >= bound
    result = []
    for a, b in zip(poly, poly[1:] + poly[:1]):
        ia, ib = inside(a), inside(b)
        if ia:
            result.append(a)
        if ia != ib:
            t = (bound - a[0]) / (b[0] - a[0])
            result.append((bound, a[1] + t * (b[1] - a[1])))
    return result


def main():
    low = F(93, 2000)
    polygon = [(low, F(3, 5) - low), (low, F(1)),
               (F(3, 10), F(1)), (F(8, 15), F(8, 15)), (F(3, 10), F(3, 10))]
    cuts = [low, F(1, 8), F(1, 4), F(3, 8), F(8, 15)]
    colors = ["#dbe9ef", "#accdd8", "#6faab9", "#27667a"]
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10,
                         "axes.spines.top": False, "axes.spines.right": False})
    fig, ax = plt.subplots(figsize=(6.7, 4.1))
    fig.subplots_adjust(left=.12, right=.70, bottom=.17, top=.94)
    for i in range(4):
        p = clip(clip(polygon, cuts[i], False), cuts[i + 1], True)
        ax.add_patch(Polygon([(float(x), float(y)) for x, y in p], facecolor=colors[i],
                             edgecolor="white", linewidth=1.8))
    ax.add_patch(Polygon([(float(x), float(y)) for x, y in polygon], fill=False,
                         edgecolor="#163849", linewidth=1.4))
    positions = [(.084, .83), (.188, .77), (.313, .70), (.437, .60)]
    for i, (x, y) in enumerate(positions):
        ax.text(x, y, rf"$I_{i+1}$", ha="center", va="center", fontsize=12,
                color="white" if i == 3 else "#163849")
    ax.set(xlim=(0, .58), ylim=(.23, 1.055), xlabel=r"Selected minimum $N_{01}$", ylabel=r"Second coordinate $N_{02}$")
    ax.set_xticks([0, .125, .25, .375, .5], ["0", r"$1/8$", r"$1/4$", r"$3/8$", r"$1/2$"])
    ax.set_yticks([.25, .5, .75, 1], [r"$1/4$", r"$1/2$", r"$3/4$", "1"])
    ax.grid(alpha=.15, zorder=0)
    labels = [r"$I_1:\;N_{01}\leq1/8$", r"$I_2:\;1/8\leq N_{01}\leq1/4$",
              r"$I_3:\;1/4\leq N_{01}\leq3/8$", r"$I_4:\;N_{01}\geq3/8$"]
    ax.legend(handles=[Patch(facecolor=c, label=l) for c, l in zip(colors, labels)],
              loc="upper left", bbox_to_anchor=(1.035, 1.0), frameon=False, fontsize=9,
              borderaxespad=0, labelspacing=1.2, handlelength=1.2)
    fig.text(.73, .54, r"$N_{03}=8/5-N_{01}-N_{02}$", fontsize=9)
    fig.text(.73, .41, r"$N_{01}\leq N_{02},N_{03}$", fontsize=9)
    fig.text(.73, .29, "All boundaries are included.\nAdjacent bins may overlap\non a boundary.", fontsize=9, linespacing=1.5, color="#526775", va="top")
    for suffix in ["pdf", "png"]:
        fig.savefig(OUT / f"contact_value_partition.{suffix}", dpi=200, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("Saved exact-domain illustration in", OUT)


if __name__ == "__main__":
    main()

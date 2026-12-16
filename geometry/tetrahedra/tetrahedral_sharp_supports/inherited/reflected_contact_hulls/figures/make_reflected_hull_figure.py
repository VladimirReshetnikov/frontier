#!/usr/bin/env python3
"""Explanatory scientific figure for the tetrahedral enclosure manuscript.

All numerical plotting here is illustrative.  None of the sampled arrays,
floating-point roots, or rendered curves enters a proof acceptance decision.
The manuscript's separate Fraction checkers establish its exact constants.

The left panel evaluates the exact algebraic boundary of the complementary
excursion region; it does not estimate that boundary by a search over t.
The right panel evaluates the weighted AM--GM dual using the paper's fixed
rational weights, with square roots evaluated only for display.
"""

from pathlib import Path
from fractions import Fraction as F
import math

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle


OUT = Path(__file__).resolve().parent

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.3,
    "axes.titlesize": 9.3,
    "axes.labelsize": 8.3,
    "xtick.labelsize": 7.7,
    "ytick.labelsize": 7.7,
    "legend.fontsize": 7.2,
    "mathtext.fontset": "dejavusans",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "axes.linewidth": 0.7,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "savefig.facecolor": "white",
})

teal = "#155d66"
teal_fill = "#d3e6e7"
amber = "#aa6d13"
amber_fill = "#f5e5c9"
gray = "#687381"
ink = "#263442"

fig, (ax, bx) = plt.subplots(1, 2, figsize=(7.25, 3.45))
fig.subplots_adjust(left=0.075, right=0.962, bottom=0.175, top=0.86, wspace=0.38)

# ----- Panel A: exact excursion boundary and five outward rectangles. -----
theta0 = float(F(327, 200))
q = theta0 - 1
b0 = q / theta0
rectangles = np.array([
    (635000, 509546),
    (509546, 635000),
    (596200, 557285),
    (557285, 596200),
    (557400, 557400),
], dtype=float) / 1e6

# The exact boundary is c=q for b<=q/theta.  On the remaining interval,
# a double root of the competitor quadratic gives the algebraic expression.
bb = np.linspace(0, q, 1601)
cc = np.where(
    bb <= b0,
    q,
    bb / (np.sqrt(theta0) - np.sqrt(np.maximum(q - bb, 0)))**2,
)

# Draw the union of rectangles as one staircase, then the admissible region.
ordered = sorted((float(x), float(y)) for x, y in rectangles)
step_x = [0.0]
step_y = [ordered[0][1]]
for i, (x, y) in enumerate(ordered):
    step_x.append(x)
    step_y.append(y)
    if i + 1 < len(ordered):
        step_x.append(x)
        step_y.append(ordered[i + 1][1])
step_x.append(ordered[-1][0])
step_y.append(0.0)
ax.fill_between(step_x, step_y, 0, color=amber_fill, zorder=1)
ax.fill_between(bb, cc, 0, color=teal_fill, zorder=2)

for x, y in rectangles:
    ax.add_patch(Rectangle((0, 0), x, y, fill=False, edgecolor=amber,
                           linewidth=0.65, alpha=0.50, zorder=3))
ax.plot(step_x, step_y, color=amber, linewidth=1.15, zorder=4)
ax.plot(bb, cc, color=teal, linewidth=1.65, zorder=5)
ax.plot([q, q], [0, q / theta0], color=teal, linewidth=1.65, zorder=5)
ax.scatter(rectangles[:, 0], rectangles[:, 1], s=14, marker="o",
           color=amber, edgecolor="white", linewidth=0.35, zorder=6)

ax.set_xlim(0, 0.67)
ax.set_ylim(0, 0.67)
ax.set_aspect("equal", adjustable="box")
ax.set_xticks([0, 0.2, 0.4, 0.6])
ax.set_yticks([0, 0.2, 0.4, 0.6])
ax.set_xlabel(r"Excursion $b$")
ax.set_ylabel(r"Complementary excursion $c$")
ax.set_title(r"A.  Excursion cover at $\theta_0=1.635$", loc="left", pad=9)
ax.legend(handles=[
    Patch(facecolor=teal_fill, edgecolor=teal, linewidth=.8,
          label="Admissible excursion pairs"),
    Patch(facecolor=amber_fill, edgecolor=amber, linewidth=.8,
          label="Five outward rectangles"),
], loc="lower left", frameon=True, framealpha=0.96,
   facecolor="white", edgecolor="#d6dadf", borderpad=0.55,
   handlelength=1.5, labelspacing=0.5)

# ----- Panel B: guaranteed diagonal slack. -----
M = float(F(443, 200))
x = F(6451, 6250)
y = F(12453, 12500)
c = 1 / (x * y)
a1 = c / x
a2 = c / y
mu = F(139, 5000)
root_constant = float((1 - a1) * mu * F(443, 200))
C = float((1 - a2) * mu)

t = np.linspace(0.060, 0.070, 401)
old = 0.15 * t*t
compat = (2/11) * t*t
dual = (3*float(c) + 2*math.sqrt(root_constant)
        + 2*np.sqrt(C*(3+t-M)) - 3*float(mu) - 3)
scale = 1e4

bx.plot(t, scale*old, color=gray, linewidth=1.5, linestyle=(0, (4, 2)),
        label=r"Previous bound: $3t^2/20$")
bx.plot(t, scale*compat, color=amber, linewidth=1.6, linestyle=(0, (2, 1.6)),
        label=r"Compatibility bound: $2t^2/11$")
bx.plot(t, scale*dual, color=teal, linewidth=1.9,
        label="New AM-GM dual")

e = float(F(16451, 250000))
d = float(F(32453, 500000))
slack = e - d
bx.axvline(e, color="#8d969f", linewidth=.7, linestyle=(0, (2, 2)), zorder=0)
bx.scatter([e], [scale*slack], s=27, facecolor="white", edgecolor=teal,
           linewidth=1.15, zorder=5)
bx.annotate("Rational certificate\n" + r"$e=0.065804$",
            xy=(e, scale*slack), xycoords="data",
            xytext=(0.0607, 8.65), textcoords="data",
            ha="left", va="center", fontsize=7.2, color=ink,
            arrowprops={"arrowstyle": "-", "color": "#7a8791",
                        "linewidth": .7, "shrinkA": 4, "shrinkB": 5})

bx.set_xlim(0.060, 0.070)
bx.set_ylim(5.15, 10.5)
bx.set_xticks([0.060, 0.065, 0.070])
bx.set_xticklabels(["0.060", "0.065", "0.070"])
bx.set_yticks([6, 7, 8, 9, 10])
bx.set_xlabel(r"Augmented-depth excess $t=L-3$")
bx.set_ylabel(r"Lower bound for $t-d_i$ ($\times10^{-4}$)")
bx.set_title("B.  Stronger diagonal slack", loc="left", pad=9)
bx.grid(axis="y", color="#e8ecef", linewidth=.5, zorder=-5)
bx.legend(loc="upper left", frameon=False, handlelength=2.4,
          borderaxespad=.1, labelspacing=.6)

for axes in (ax, bx):
    axes.tick_params(direction="out", length=3.0, width=.6, color="#65717b")
    axes.spines["bottom"].set_color("#65717b")
    axes.spines["left"].set_color("#65717b")

base = OUT / "reflected_hull_geometry"
fig.savefig(base.with_suffix(".pdf"), metadata={
    "Title": "Complementary excursions and stronger product-support diagonal slack",
    "Subject": "Explanatory figure; all proof decisions use separate exact arithmetic",
    "Creator": "Matplotlib",
})
fig.savefig(base.with_suffix(".png"), dpi=240)
plt.close(fig)
print(base.with_suffix(".pdf"))
print(base.with_suffix(".png"))

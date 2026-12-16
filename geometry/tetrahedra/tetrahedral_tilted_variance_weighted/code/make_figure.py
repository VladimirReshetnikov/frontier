#!/usr/bin/env python3
"""Illustrative plots only; this file is not part of proof acceptance."""
from pathlib import Path
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FormatStrFormatter

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import check_analytic as proof

e, q, local, d = map(float, [proof.E, proof.Q, proof.G, proof.D])
A, b = map(float, [proof.A, proof.b])
cloc, cglob = map(float, [proof.CG, proof.CE])
def row(c, g):
    return 1-c*g-d*(3+g)**2/3+d*d*(3+g)-d**3

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9,
    "axes.titlesize": 11,
    "axes.labelsize": 9,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.edgecolor": "#7c8b93",
    "axes.labelcolor": "#183d50",
    "text.color": "#183d50",
    "xtick.color": "#526775",
    "ytick.color": "#526775",
    "pdf.fonttype": 42,
})
fig, axes = plt.subplots(2, 1, figsize=(7.0, 7.4),
                         gridspec_kw={"height_ratios": [1.1, 1]},
                         constrained_layout=True)
ax = axes[0]
g1 = np.linspace(0, local, 250)
g2 = np.linspace(local, e, 400)
gall = np.linspace(0, e, 500)
ax.plot(g1, row(cloc, g1), color="#007f9c", lw=2.3, label="Local row bound")
ax.plot(g2, row(cglob, g2), color="#50717f", lw=2.3, label="Global row bound")
ax.plot(gall, np.where(gall <= q, A, A-b*(gall-q)),
        color="#c06a25", lw=1.8, ls="--", label="Common affine certificate")
ax.scatter([q], [A], color="#c06a25", s=30, zorder=4)
ax.axvline(q, color="#b8c7cd", lw=.8, ls=":")
ax.axvline(local, color="#b8c7cd", lw=.8, ls=":")
ax.text(q+.001, A+.002, r"$q=0.004775$", fontsize=8)
ax.set(xlim=(0,e+.0005), xlabel=r"Row excess $g=\sum p_j-3$",
       ylabel="Lower bound for shifted product",
       title="A. A local estimate carried through the full row range")
ax.grid(axis="y", color="#e5ecef", lw=.7)
ax.legend(frameon=False, loc="lower left", fontsize=8)

ax = axes[1]
theta = np.array([1.6307, 102191/62500, 81753/50000, 409/250])
values = 9/np.cbrt(theta)
labels = ["Tilted supports", "Shifted contacts", "Reflected contact hulls", "This paper"]
colors = ["#8aa4b0", "#50717f", "#007f9c", "#c06a25"]
y = np.arange(4)
ax.hlines(y, 7.6377, values, colors=colors, alpha=.35, linewidth=1.4)
ax.scatter(values, y, c=colors, s=[38,38,42,60], zorder=4)
for yi, value in enumerate(values):
    ax.annotate(f"{value:.12f}", (value, yi), xytext=(0, -15),
                textcoords="offset points", ha="center", va="top", fontsize=8)
ax.set_yticks(y, labels)
ax.set_ylim(3.55, -.45)
ax.set_xlim(7.6377, 7.6470)
ax.set_xlabel("Universal upper endpoint (zoomed axis)")
ax.set_title("B. Comparison with all three supplied final bounds", pad=12)
ax.xaxis.set_major_formatter(FormatStrFormatter("%.3f"))
ax.grid(axis="x", color="#e5ecef", lw=.7)
ax.text(.99, -.27, "Lower endpoint in every case: 4.5",
        transform=ax.transAxes, ha="right", fontsize=8, color="#526775")
fig.savefig(ROOT/"figures/row_bounds_and_endpoints.pdf", bbox_inches="tight")
fig.savefig(ROOT/"figures/row_bounds_and_endpoints.png", dpi=170, bbox_inches="tight")
plt.close(fig)


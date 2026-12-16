#!/usr/bin/env python3
"""Generate the paper's exact-data and explicit-formula figures.

Requires matplotlib and numpy. No data are fitted. Stirling valuations
come from an integer recurrence; radius curves use the proved formulas.
"""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from verify_stirling_edges import first_kind_rows, valuation, lower_bound

ROOT = Path(__file__).resolve().parents[1]
FIGS = ROOT / "figures"
FIGS.mkdir(exist_ok=True)
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 10,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.titleweight": "semibold", "axes.labelcolor": "#223044",
    "axes.edgecolor": "#8291a3", "xtick.color": "#42536a",
    "ytick.color": "#42536a", "pdf.fonttype": 42,
})
navy, teal, orange = "#163858", "#047c82", "#ce7038"
rows = first_kind_rows(27)
fig, axes = plt.subplots(1, 2, figsize=(9.4, 3.65), layout="constrained")
for ax, (n, p) in zip(axes, [(16, 2), (27, 3)]):
    x = np.arange(n)
    vals = np.array([valuation(rows[n][int(k)+1], p) for k in x])
    low = np.array([lower_bound(n-1, int(k), p) for k in x])
    on = vals == low
    ax.plot(x, low, color=navy, lw=1.6, label="Lower valuation polygon")
    ax.scatter(x[~on], vals[~on], s=25, facecolor="white", edgecolor=orange,
               linewidth=1.25, zorder=4, label="Above the polygon")
    ax.scatter(x[on], vals[on], s=34, color=teal, zorder=5,
               label="Exact contact")
    ax.set_title(rf"$n={n}$, prime $p={p}$")
    ax.set_xlabel(r"Coefficient index $k=m-1$")
    ax.set_ylabel(rf"$v_{{{p}}}(c({n},k+1))$")
    ax.grid(axis="y", color="#dce3eb", lw=.7)
    ax.set_axisbelow(True)
    ax.set_ylim(-.7, max(vals)+1.2)
    ax.set_xlim(-.6, n-.4)
axes[0].legend(fontsize=8, frameon=False, loc="upper right")
for ext in ["pdf", "png"]:
    fig.savefig(FIGS / f"stirling_polygons.{ext}", dpi=190)
plt.close(fig)

M = np.linspace(.2, .75, 1001)
cubic = (2/3) / np.sqrt(3*M)
quadratic = 1/(4*M)
sharp = np.where(M <= 1/3, cubic, np.where(M >= 1/2, quadratic, 1-M))
fig, axes = plt.subplots(1, 2, figsize=(9.4, 3.65), layout="constrained")
for ax in axes:
    ax.axvspan(1/3, 1/2, color=teal, alpha=.09)
    ax.plot(M, quadratic, color="#8295b1", ls=(0,(5,3)), lw=1.3,
            label="Quadratic vertex")
    ax.plot(M, cubic, color=orange, ls=(0,(2,2)), lw=1.4,
            label="Cubic vertex")
    ax.plot(M, sharp, color=navy, lw=2.2, label="Sharp common radius")
    ax.axvline(1/3, color="#aab5c1", lw=.8)
    ax.axvline(1/2, color="#aab5c1", lw=.8)
    ax.set_xlabel(r"Total coefficient budget $M$")
    ax.set_ylabel(r"Inverse radius $\rho$")
    ax.grid(axis="y", color="#dce3eb", lw=.7)
    ax.set_axisbelow(True)
axes[0].set(title="Three phases for arities 2 and 3", xlim=(.2,.75), ylim=(.29,.95))
axes[0].legend(frameon=False, fontsize=8, loc="upper right")
axes[1].set(title="A mixture improves on both vertices", xlim=(.31,.52), ylim=(.46,.71))
axes[1].scatter([.4],[.6],color=teal,s=38,zorder=6)
axes[1].annotate(r"$M=2/5,\ \rho=3/5$", xy=(.4,.6), xytext=(.405,.67),
                 fontsize=9, arrowprops={"arrowstyle":"-", "color":teal}, color=teal)
for ext in ["pdf", "png"]:
    fig.savefig(FIGS / f"inverse_budget_phases.{ext}", dpi=190)
plt.close(fig)
print("Wrote Stirling polygon and inverse-budget figures (PDF and PNG).")

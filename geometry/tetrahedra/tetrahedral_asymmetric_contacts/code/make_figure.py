#!/usr/bin/env python3
"""Explanatory publication figure; no numerical acceptance decisions."""
from pathlib import Path
from fractions import Fraction as F
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import ScalarFormatter

ROOT = Path(__file__).resolve().parent.parent
params = json.loads((ROOT/"verification/envelope_params.json").read_text())
A, b, d, u = [float(F(params[k])) for k in ["A", "b", "d", "u"]]
dstar = float(F(59689623, 10**9))
eps = d-dstar
c = (A-b*d)/(u-d)
theta = 81859/50000
grid = np.linspace(0, eps*1.14, 300)
corner = 2*((A-b*grid)*(A+c*grid)**3)**0.25
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "pdf.fonttype": 42, "savefig.facecolor": "white"})
fig, axes = plt.subplots(1, 2, figsize=(7.6, 3.6),
                         gridspec_kw={"width_ratios": [1.1, 1]})
ax = axes[0]
ax.plot(grid*1000, corner, color="#167978", linewidth=2)
ax.axhline(theta, color="#b35c3a", linestyle="--", linewidth=1.2, label="Target 1.63718")
ax.axvline(eps*1000, color="#536873", linestyle=":", linewidth=1.2)
y = 2*((A-b*eps)*(A+c*eps)**3)**0.25
ax.scatter([eps*1000], [y], color="#167978", zorder=5)
ax.annotate("Forced deficit", xy=(eps*1000, y), xytext=(1.05, 1.63670),
            arrowprops={"arrowstyle": "->", "color": "#536873"}, color="#183e50")
ax.set_title("Gain from the distinguished contact", loc="left", fontsize=9.5, pad=12)
ax.set_xlabel(r"Distinguished deficit $\delta_0$ ($10^{-3}$)")
ax.set_ylabel("Certified lower bound for a corner")
ax.yaxis.set_major_formatter(ScalarFormatter(useOffset=False))
ax.grid(alpha=.18)
ax.legend(loc="lower right", frameon=False, fontsize=8)

ax = axes[1]
labels = ["Joint tilted supports", "Tilted variance", "Local envelopes", "This paper"]
thresholds = np.array([81791/50000, 409/250, 81809/50000, 81859/50000])
values = 9/np.cbrt(thresholds)
ys = np.arange(4)[::-1]
colors = ["#73878f", "#7c8f98", "#456776", "#167978"]
for y0, value, label, color in zip(ys, values, labels, colors):
    ax.scatter([value], [y0], color=color, s=42, zorder=3)
    ax.text(7.63607, y0+.18, label, fontsize=9, color="#183e50")
    ax.text(value+.000035, y0-.12, f"{value:.9f}", fontsize=8.5, color=color)
ax.set_xlim(7.63603, 7.63878)
ax.set_ylim(-.55, 3.5)
ax.set_yticks([])
ax.set_xticks([7.636, 7.637, 7.638])
ax.xaxis.set_major_formatter(ScalarFormatter(useOffset=False))
ax.set_title("Upper endpoints (magnified)", loc="left", fontsize=9.5, pad=12)
ax.set_xlabel("Enclosing-tetrahedron volume ratio")
ax.grid(axis="x", alpha=.18)
fig.tight_layout(w_pad=2.7)
fig.savefig(ROOT/"figures/certificate_gain.pdf", bbox_inches="tight")
fig.savefig(ROOT/"figures/certificate_gain.png", dpi=170, bbox_inches="tight")
print("Figure generated.")

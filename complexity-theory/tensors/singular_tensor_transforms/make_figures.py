"""Recreate the paper's analytic phase diagram; these are not timing data."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
(ROOT / "figures").mkdir(exist_ok=True)
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 10,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.labelcolor": "#172e46", "text.color": "#172e46",
    "xtick.color": "#42586b", "ytick.color": "#42586b",
    "pdf.fonttype": 42, "ps.fonttype": 42,
})
fig, ax = plt.subplots(figsize=(7.0, 3.5), constrained_layout=True)
x = np.linspace(0, 1, 501)
ax.axvspan(0.5, 1, color="#eaf4f0", zorder=0)
ax.plot(x, np.maximum(0, 0.5-x), color="#006a65", linewidth=2.8)
ax.axvline(0.5, color="#a04c32", linewidth=1, linestyle="--")
ax.scatter([0.5], [0], s=44, facecolors="white", edgecolors="#a04c32", zorder=4)
ax.set_xlim(0, 1)
ax.set_ylim(-0.035, 0.56)
ax.set_xticks([0, .25, .5, .75, 1])
ax.set_yticks([0, .1, .2, .3, .4, .5])
ax.set_xlabel(r"Rank-loss exponent $\alpha$: $R/N=(\log_2 n)^{-\alpha+o(1)}$")
ax.set_ylabel(r"Optimal exponent $\gamma$ in $C/N=(\log_2 n)^{\gamma+o(1)}$")
ax.text(.10, .46, r"$\gamma=\frac{1}{2}-\alpha$", fontsize=13)
ax.text(.73, .25, "Linear size with\na fixed margin", ha="center", color="#006a65")
ax.annotate("Critical endpoint:\nzero log exponent,\nlinear size unresolved", xy=(.5, 0),
            xytext=(.50, .36), ha="center", fontsize=9, color="#a04c32",
            arrowprops={"arrowstyle": "-", "color": "#a04c32"})
ax.grid(axis="y", alpha=.18)
fig.savefig(ROOT / "figures" / "phase_diagram.pdf")
fig.savefig(ROOT / "figures" / "phase_diagram.png", dpi=200)
plt.close(fig)
print("Created analytic phase diagram (no empirical runtime claims).")

#!/usr/bin/env python3
"""Regenerate the manuscript's comparison of proved asymptotic coefficients."""
from pathlib import Path
import math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
CT = math.pi / math.log(2) * math.sqrt(51230542372713 / 10240000000000)
PRIOR = 10.336723985547
d = np.linspace(0.51, 4.0, 500)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})
fig, ax = plt.subplots(figsize=(7.2, 4.0), layout="constrained")
ax.plot(d, PRIOR * 3 * d, color="#5C6370", ls="--", lw=1.8,
        label="Prior direct literal bound")
ax.plot(d, CT * 3 * d, color="#377DA3", lw=1.7,
        label="New contractor, direct encoding")
ax.plot(d, CT * (3 * d - 1.5), color="#B54D32", lw=2.3,
        label="New contractor and cycle reduction")
ax.scatter([1], [1.5 * CT], color="#B54D32", s=30, zorder=4)
ax.annotate("At density 1: 15.2065", xy=(1, 1.5 * CT),
            xytext=(1.2, 5), fontsize=9, color="#873921",
            arrowprops={"arrowstyle": "-", "color": "#B54D32", "lw": .8})
ax.set(xlim=(.5, 4), ylim=(0, 130),
       xlabel=r"Clause density $d=m/n$ (fixed, connected exact-3-CNF)",
       ylabel=r"Coefficient on $n/\sqrt{\log_2 n}$ in the base-two exponent")
ax.set_xticks([.5, 1, 1.5, 2, 2.5, 3, 3.5, 4])
ax.grid(axis="y", color="#E3E6E8", lw=.6)
ax.set_axisbelow(True)
ax.legend(loc="upper left", frameon=False, fontsize=9)
out = ROOT / "figures"
out.mkdir(exist_ok=True)
fig.savefig(out / "density_coefficients.pdf", metadata={
    "Title": "Fixed-density SAT exponent coefficients",
    "Subject": "Proved upper-bound formulas, not measured runtimes",
})
fig.savefig(out / "density_coefficients.png", dpi=200)
print(f"Wrote {out / 'density_coefficients.pdf'}")

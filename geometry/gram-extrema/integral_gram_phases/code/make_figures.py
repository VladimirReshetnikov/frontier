#!/usr/bin/env python3
"""Regenerate the publication figure (drawing only; not a proof certificate)."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "figures"
OUT.mkdir(exist_ok=True)
plt.rcParams.update({
    "font.family": "DejaVu Serif",
    "mathtext.fontset": "dejavuserif",
    "font.size": 10,
    "axes.labelsize": 11,
    "axes.titlesize": 12,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})
fig, ax = plt.subplots(figsize=(7.3, 3.6), constrained_layout=True)
c0, c1 = 5/36, 1/6
ax.axvspan(c0, c1, color="#F3DDA2", alpha=.42, lw=0)
ax.axvspan(c1, .5, color="#D6EDE8", alpha=.55, lw=0)
x = np.linspace(.1, c0, 150)
ax.plot(x, 1-4*x, "--", color="#8A9099", lw=1.8,
        label="Parity bound; not sharp below 5/36")
x = np.linspace(c0, c1, 80)
ax.plot(x, 1-4*x, color="#AE6C0D", lw=3, label=r"Sharp phase I: $1-4c$")
x = np.linspace(c1, .5, 200)
ax.plot(x, .5-x, color="#14796B", lw=3, label=r"Sharp phase II: $1/2-c$")
ax.scatter([c0, c1], [4/9, 1/3], c=["#AE6C0D", "#14796B"], s=32, zorder=5)
for x, y in [(c0, 4/9), (c1, 1/3)]:
    ax.plot([x,x], [0,y], ":", color="#777D83", lw=1)
ax.annotate("First sharp density", xy=(c0,4/9), xytext=(.225,.535),
            arrowprops={"arrowstyle":"->", "color":"#555D66", "lw":.9},
            color="#414951", fontsize=9)
ax.set_xlim(.1,.5)
ax.set_ylim(0,.64)
ax.set_xticks([.1,c0,c1,.25,.375,.5],
              ["0.10", r"$5/36$", r"$1/6$", "0.25", "0.375", "0.50"])
ax.set_yticks([0,.2,.4,.6])
ax.set_xlabel(r"Zero-minor density $c=z/n^2$")
ax.set_ylabel(r"Minimum normalized energy $E/n^2$")
ax.set_title("Two exact phases and an arithmetic threshold", loc="left", pad=12)
ax.grid(axis="y", color="#DBDFE4", lw=.65)
ax.set_axisbelow(True)
ax.spines[["top","right"]].set_visible(False)
ax.spines[["bottom","left"]].set_color("#9CA4AB")
ax.legend(loc="upper right", bbox_to_anchor=(1,.80), frameon=False, fontsize=9)
fig.savefig(OUT/"phase_diagram.pdf", metadata={"Title":"Sharp Gram-energy phases","Author":"Research note"})
fig.savefig(OUT/"phase_diagram.png", dpi=220)
print("Wrote figures/phase_diagram.pdf and figures/phase_diagram.png")


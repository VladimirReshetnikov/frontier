#!/usr/bin/env python3
"""Create explanatory figures; no numerical output is used as a proof input."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "figures"
OUT.mkdir(exist_ok=True)
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 10,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.labelcolor": "#17394a", "text.color": "#17394a",
    "axes.edgecolor": "#9aa9b1", "xtick.color": "#526775",
    "ytick.color": "#526775", "pdf.fonttype": 42,
})
theta = 81 / 50
d = theta - 1
b = np.linspace(0, d, 2400)
cut = d / theta
c = np.full_like(b, d)
v = b > cut
c[v] = b[v] * (2*theta - 1 - b[v] + 2*np.sqrt(np.maximum(0, theta*(d-b[v])))) / (1+b[v])**2
rectangles = [(0.62, 0.499732), (0.499732, 0.62),
              (0.5828, 0.545569), (0.545569, 0.5828), (0.5456, 0.5456)]
outer = np.max([np.where(b <= u, w, 0) for u,w in rectangles], axis=0)
fig, ax = plt.subplots(figsize=(6.8, 3.9), layout="constrained")
ax.fill_between(b, 0, outer, color="#f1d7ae", alpha=0.7, label="Five-rectangle outer cover")
ax.fill_between(b, 0, c, color="#a8c9d6", alpha=0.9, label="Full complementary-pair region")
ax.plot(b, c, color="#17394a", lw=1.9)
ax.plot(b, outer, color="#af721e", lw=1.5, drawstyle="steps-post")
ax.axvline(0.5456, color="#8b9ca5", lw=.8, ls=":")
ax.axvline(0.5828, color="#8b9ca5", lw=.8, ls=":")
ax.set(xlim=(0.35,0.635), ylim=(0.35,0.635), xlabel="Excursion $b$", ylabel="Complementary excursion $c$")
ax.set_xticks([.35,.40,.45,.50,.5456,.5828,.62])
ax.set_xticklabels([".35",".40",".45",".50",".5456",".5828",".62"])
ax.legend(loc="lower left", frameon=True, facecolor="white", edgecolor="none", fontsize=8.6)
ax.set_title(r"Excursion constraints at $\theta=81/50$", loc="left", weight="bold", pad=11)
fig.savefig(OUT / "complementary_cover.pdf")
fig.savefig(OUT / "complementary_cover.png", dpi=170)
plt.close(fig)

e = np.linspace(0, .09, 500)
fig, ax = plt.subplots(figsize=(6.8,3.4), layout="constrained")
ax.plot(e, 2*(1-e)**3, color="#17394a", lw=2, label=r"Depth-gap threshold $2(1-e)^3$")
ax.axhline(theta, color="#af721e", lw=1.3, ls="--", label=r"Certified target $81/50$")
chosen = 555/8192
ax.plot([chosen],[2*(1-chosen)**3], "o", color="#af721e", ms=5)
ax.annotate(r"$e=555/8192$", (chosen, 2*(1-chosen)**3), xytext=(.036,1.71),
            arrowprops={"arrowstyle":"->", "color":"#526775"}, color="#17394a")
ax.set(xlabel="Retained depth surplus $e$", ylabel="Allowed proof threshold", xlim=(0,.09), ylim=(1.48,2.03))
ax.legend(loc="upper right", frameon=False, fontsize=8.8)
ax.set_title("The analytic tradeoff in the normalization", loc="left", weight="bold", pad=10)
fig.savefig(OUT / "depth_tradeoff.pdf")
fig.savefig(OUT / "depth_tradeoff.png", dpi=170)
plt.close(fig)
print("Created the two explanatory figures.")

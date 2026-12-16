#!/usr/bin/env python3
"""Publication figures from the exact certificate; plots are illustrative."""
from pathlib import Path
from fractions import Fraction as F
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = Path(__file__).resolve().parents[2] / "output/tetrahedral_depth_profiles"
if (Path(__file__).resolve().parents[1] / "data/profiles.json").exists():
    BASE = Path(__file__).resolve().parents[1]
DATA = BASE / "data/profiles.json"
BASE.joinpath("figures").mkdir(parents=True, exist_ok=True)
document = json.loads(DATA.read_text())
theta = F(document["theta"])
cases = document["cases"]

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9,
    "axes.titlesize": 11,
    "axes.labelsize": 9,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "pdf.fonttype": 42,
    "savefig.facecolor": "white",
})
ink, teal, gold, grey = "#183F50", "#168778", "#B96A25", "#8797A0"
names = ["Depth caps", "Asymmetric contacts", "Sharp supports", "Enriched contacts", "This paper"]
thresholds = [F(216324158,132203125), F(81859,50000), F(163723,100000), F(82029,50000), theta]
uppers = np.array([(729/float(t))**(1/3) for t in thresholds])
colors = [grey, grey, grey, ink, teal]

fig, axes = plt.subplots(2, 1, figsize=(7.0, 6.5),
                         gridspec_kw={"height_ratios":[1, 2.3]}, constrained_layout=True)
ax = axes[0]
ax.hlines(0, 4.5, uppers[-1], color=teal, linewidth=6)
ax.plot([4.5, uppers[-1]], [0,0], "o", color=teal, markersize=7)
ax.text(4.5, .24, "Lower bound  4.5", ha="left", color=ink)
ax.text(uppers[-1], .24, f"Upper bound ≈ {uppers[-1]:.12f}", ha="right", color=ink)
ax.text((4.5+uppers[-1])/2, -.3, f"Remaining interval width ≈ {uppers[-1]-4.5:.12f}",
        ha="center", color=ink, fontsize=9)
ax.set_xlim(4.35, 7.8)
ax.set_ylim(-.62, .62)
ax.set_yticks([])
ax.set_title("Full scale: the extremal value remains undetermined", loc="left", color=ink)
ax.spines["left"].set_visible(False)
ax.set_xticks([4.5,5,5.5,6,6.5,7,7.5])
ax.grid(axis="x", alpha=.15)
ax = axes[1]
for i,(name,u,col) in enumerate(zip(names,uppers,colors)):
    y = 4-i
    ax.hlines(y, 7.6295, u, color=col, linewidth=1.3, alpha=.6)
    ax.plot(u,y,"o",color=col,markersize=7 if i<4 else 9)
    ax.annotate(f"{u:.12f}", (u,y), xytext=(0,10),
                textcoords="offset points",ha="center", color=col,fontsize=9)
ax.set_yticks([4,3,2,1,0], names)
ax.set_xlim(7.6294,7.6382)
ax.set_ylim(-.55,4.65)
ax.set_title("Magnified comparison of upper endpoints", loc="left", color=ink)
ax.set_xlabel("Minimum enclosing-tetrahedron volume / body volume")
ax.ticklabel_format(axis="x", useOffset=False)
ax.grid(axis="x",alpha=.18)
fig.savefig(BASE/"figures/bound_comparison.pdf", bbox_inches="tight")
fig.savefig(BASE/"figures/bound_comparison.png", dpi=170, bbox_inches="tight")
plt.close(fig)

edges = [float(F(c["lo"])) for c in cases] + [float(F(cases[-1]["hi"]))]
dc = [float(F(c["uniform"]["d"]["rational"])) for c in cases]
ds = [float(F(c["special"]["d"]["rational"])) for c in cases]
margins = [float(min(F(v["margin"]) for v in c["sharp"]["vertices"]["vertices"]))
           for c in cases]
fig, axes = plt.subplots(2,1,figsize=(7.0,5.6),sharex=True,constrained_layout=True,
                         gridspec_kw={"height_ratios":[1.5,1]})
ax=axes[0]
ax.stairs(dc,edges,baseline=None,color=ink,linewidth=1.9,label="Common diagonal cap")
ax.stairs(ds,edges,baseline=None,color=teal,linewidth=1.9,label="Distinguished diagonal cap")
ax.set_ylabel("Certified upper cap")
ax.set_title("Coordinated bounds for tilted diagonal coordinates",loc="left",color=ink)
ax.legend(frameon=False,loc="upper left",fontsize=8)
ax.grid(alpha=.18)
ax.set_ylim(.0475,.067)
ax=axes[1]
ax.stairs(margins,edges,color=gold,linewidth=1.8,fill=True,alpha=.65)
ax.axhline(0,color=ink,linewidth=.8)
ax.set_ylabel("Minimum vertex margin")
ax.set_xlabel("Largest original supporting depth")
ax.set_title(r"Exact certificate margin: $16\,\prod_i U_i-\theta^4$",loc="left",color=ink)
ax.grid(alpha=.18)
ax.set_xlim(.5,1.225)
fig.savefig(BASE/"figures/depth_profiles.pdf",bbox_inches="tight")
fig.savefig(BASE/"figures/depth_profiles.png",dpi=170,bbox_inches="tight")
plt.close(fig)
print("Created two PDF figures and PNG previews.")

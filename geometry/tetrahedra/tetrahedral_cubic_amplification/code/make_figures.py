#!/usr/bin/env python3
"""Generate explanatory figures; no figure is used in proof acceptance."""
from pathlib import Path
from fractions import Fraction as F
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FormatStrFormatter

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "figures"
OUT.mkdir(exist_ok=True)
P = json.loads((ROOT/"code/depth_strata_parameters.json").read_text())["global"]
theta, e = float(F(P["theta"])), float(F(P["e"]))
endpoint = (729/theta)**(1/3)
previous = (18076921875/40694834)**(1/3)
INK, TEAL, GREY = "#183F50", "#007F87", "#607787"
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9, "axes.titlesize": 11,
    "axes.labelsize": 9, "axes.spines.top": False, "axes.spines.right": False,
    "pdf.fonttype": 42, "ps.fonttype": 42, "text.color": INK,
    "axes.labelcolor": INK, "axes.edgecolor": "#BCC9CF",
    "xtick.color": GREY, "ytick.color": INK,
})


def save(fig, name):
    fig.savefig(OUT/(name+".pdf"), bbox_inches="tight")
    fig.savefig(OUT/(name+".png"), dpi=180, bbox_inches="tight")
    plt.close(fig)


fig, axes = plt.subplots(3, 1, figsize=(7.1, 6.6),
                         gridspec_kw={"height_ratios": [0.7, 2.2, 1.15]},
                         layout="constrained")
ax = axes[0]
ax.set_title("The full interval remains wide", loc="left", color=INK, weight="bold")
ax.plot([4.5, endpoint], [0, 0], color=TEAL, linewidth=6, solid_capstyle="round")
ax.scatter([4.5, endpoint], [0, 0], s=36, color=INK, zorder=3)
ax.text(4.5, .27, "Lower endpoint  4.5", ha="left", fontsize=8)
ax.text(endpoint, .27, "Upper endpoint  7.629994853874...", ha="right", fontsize=8)
ax.set_xlim(4.35, 7.8); ax.set_ylim(-.23,.65); ax.set_yticks([])
ax.set_xticks([4.5,5,6,7,7.63])
ax.spines["left"].set_visible(False)

labels = ["Supporting depths", "Asymmetric contacts", "Sharp supports",
          "Latest input: depth profiles", "This paper"]
values = [(729/(216324158/132203125))**(1/3),
          (729/(81859/50000))**(1/3),
          (729/(163723/100000))**(1/3), previous, endpoint]
ax = axes[1]
ax.set_title("All four supplied upper bounds", loc="left", color=INK, weight="bold")
for y, v in enumerate(values):
    color = TEAL if y==4 else GREY
    ax.plot([7.6296,v], [y,y], color=color, alpha=.35, lw=2)
    ax.scatter([v],[y],s=30,color=color,zorder=3)
    ax.text(7.6384,y,f"{v:.12f}",ha="left",va="center",fontsize=7.8,color=color)
ax.set_yticks(range(5),labels); ax.invert_yaxis()
ax.set_xlim(7.6296,7.6410); ax.set_xticks([7.630,7.632,7.634,7.636,7.638])
ax.xaxis.set_major_formatter(FormatStrFormatter("%.3f"))
ax.grid(axis="x",color="#DCE5E9",linewidth=.6)
ax.spines["left"].set_visible(False)

ax=axes[2]
ax.set_title("The new improvement, magnified",loc="left",color=INK,weight="bold")
ax.axvline(7.63,color="#A3ADB2",lw=1,linestyle="--")
ax.text(7.63,-.55,"7.63",ha="center",fontsize=8,color=GREY)
for y,(name,v,color) in enumerate([("Latest input",previous,GREY),
                                  ("This paper",endpoint,TEAL)]):
    ax.scatter(v,y,s=48,color=color,zorder=3)
    ax.text(v,y+.19,f"{v:.15f}",ha="center",va="top",fontsize=8,color=color)
ax.set_yticks([0,1],["Latest input","This paper"])
ax.set_ylim(1.5,-.75); ax.set_xlim(7.629972,7.630092)
ax.set_xticks([7.62998,7.63000,7.63004,7.63008])
ax.xaxis.set_major_formatter(FormatStrFormatter("%.5f"))
ax.spines["left"].set_visible(False)
save(fig,"bound_comparison")

L=3+e
a=np.linspace((L-1)/4,np.sqrt(3*theta)-1,500)
h=np.minimum(theta,2*theta/(1+a))
common_lower=np.maximum(0,L-2*a-theta)
special_lower=np.maximum.reduce([np.zeros_like(a),1+a-h,L-2*a-h])
special_upper=np.minimum(a,2+e-a)+np.minimum(1,theta/(1+a))
fig,axes=plt.subplots(1,2,figsize=(7.1,2.85),layout="constrained")
fig.suptitle("Keeping the largest original depth in the contact bounds",
             fontsize=11,color=INK,weight="bold")
ax=axes[0]
ax.plot(a,common_lower,label="Common lower cap",color=GREY,lw=1.8)
ax.plot(a,special_lower,label="Distinguished lower cap",color=TEAL,lw=1.8)
ax.axhline(.5,color="#ADB9BF",linestyle=":",lw=1,label="Certificate ceiling")
ax.set_ylabel("Lower contact bound")
ax.legend(frameon=False,fontsize=7.5,loc="upper left")
ax=axes[1]
ax.plot(a,1+a,label="Common upper cap",color=GREY,lw=1.8)
ax.plot(a,special_upper,label="Distinguished upper cap",color=TEAL,lw=1.8)
ax.set_ylabel("Upper contact bound")
ax.legend(frameon=False,fontsize=7.5,loc="upper left")
for ax in axes:
    ax.set_xlabel("Largest original depth  a")
    ax.grid(alpha=.2); ax.set_xlim(a[0],a[-1])
save(fig,"depth_caps")
print("Wrote explanatory PDF and PNG figures in",OUT)

#!/usr/bin/env python3
"""Explanatory plots only. No plotted decimal participates in a proof test."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
theta0, theta = 327/200, 102191/62500
D, e = 8461/4096, 41121/625000


def psi(x):
    return 2-6*x+(36/5)*x*x-(608/125)*x**3+(1208/625)*x**4-(2/5)*x**5+(4/125)*x**6


def paired(x):
    return 2/3+(theta0-2/3)*(2+x)/D


plt.rcParams.update({"font.family":"DejaVu Sans", "font.size":9,
                     "axes.spines.top":False, "axes.spines.right":False})
fig, (ax, bx) = plt.subplots(2, 1, figsize=(6.5, 6.0))
x = np.linspace(e-0.000025, e+0.000025, 500)
ax.plot(x, psi(x), color="#174a68", lw=2, label=r"Depth ceiling $\Psi(e)$")
ax.plot(x, paired(x), color="#b05229", lw=2, label="Effective-pair ceiling")
ax.fill_between(x, np.minimum(psi(x), paired(x)), theta0-0.000085, alpha=.10, color="#174a68")
ax.plot([e],[theta],"o",color="#1e7957",ms=5,label="Chosen rational target")
ax.axhline(theta0, ls=":", color="0.55", lw=.9)
ax.set_xlim(x[0],x[-1]);ax.set_ylim(theta0-0.00008,theta0+0.00016)
ax.set_xlabel("Depth-gap parameter e (zoomed)")
ax.set_ylabel(r"Threshold $\theta$")
ax.ticklabel_format(style="plain",useOffset=False)
ax.tick_params(axis="x",labelrotation=20)
ax.legend(fontsize=7.5,frameon=False,loc="upper right")
ax.set_title("A. Rational parameter selection",loc="left",fontweight="bold",fontsize=10)

labels=["Support compatibility","Tangent refinement","Support coupling","This paper"]
values=[9/(1.621)**(1/3),9/(1.62511)**(1/3),9/(1.630005)**(1/3),9/theta**(1/3)]
for i,(label,value) in enumerate(zip(labels,values)):
    color="#1e7957" if i==3 else "#174a68"
    bx.plot(value,3-i,"o",ms=6,color=color)
    bx.annotate(f"{value:.9f}",(value,3-i),xytext=(0,9),textcoords="offset points",ha="center",fontsize=8,color=color)
bx.set_yticks([3,2,1,0],labels)
bx.set_xlim(7.636,7.665);bx.set_ylim(-.4,3.7)
bx.set_xlabel("Universal upper endpoint (zoomed)")
bx.grid(axis="x",color=".90",lw=.7)
bx.set_title("B. Comparison of proved endpoints",loc="left",fontweight="bold",fontsize=10)
fig.tight_layout(h_pad=2.4)
(ROOT/"figures").mkdir(exist_ok=True)
fig.savefig(ROOT/"figures/depth_transfer_and_bounds.pdf",bbox_inches="tight")
fig.savefig(ROOT/"figures/depth_transfer_and_bounds.png",dpi=180,bbox_inches="tight")
plt.close(fig)

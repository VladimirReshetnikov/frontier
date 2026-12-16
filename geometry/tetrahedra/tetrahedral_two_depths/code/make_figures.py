#!/usr/bin/env python3
"""Explanatory figures; no plotted or floating value enters a proof test."""
from pathlib import Path
from fractions import Fraction as F
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parents[1]
records=[
    ("Coupled depths", F(16257362402,9919921875)),
    ("Depth profiles", F(40694834,24796875)),
    ("Cubic amplification", F(13565334,8265625)),
    ("Two depths, old finite theorem", F(8139434,4959375)),
    ("Two depths, new finite theorem", F(1018547758,619921875)),
]
values=[9/float(t)**(1/3) for _,t in records]
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10,"axes.spines.top":False,
                     "axes.spines.right":False,"axes.spines.left":False})
fig,axes=plt.subplots(2,1,figsize=(9.2,6.2),gridspec_kw={"height_ratios":[1,2.6]})
ax=axes[0]
ax.hlines(0,4.5,values[-1],color="#173f50",linewidth=7)
ax.scatter([4.5,values[-1]],[0,0],color="#173f50",s=65,zorder=3)
ax.scatter([values[2]],[0],color="#be7440",s=26,zorder=4)
ax.annotate("Lower endpoint  4.5",(4.5,0),xytext=(0,21),textcoords="offset points",
            ha="left",weight="bold",color="#173f50")
ax.annotate("New upper endpoint  7.62712793",(values[-1],0),xytext=(0,21),
            textcoords="offset points",ha="right",weight="bold",color="#173f50")
ax.set_xlim(4.35,7.80);ax.set_ylim(-.35,.55);ax.set_yticks([])
ax.set_xticks([4.5,5,5.5,6,6.5,7,7.5]);ax.set_title("The full remaining interval",loc="left",pad=18)
ax=axes[1]
colors=["#8d9da6","#698391","#be7440","#3c8b8b","#173f50"]
for i,((name,_),value,color) in enumerate(zip(records,values,colors)):
    y=4-i
    ax.hlines(y,7.6268,value,color=color,alpha=.25,linewidth=2)
    ax.scatter(value,y,color=color,s=70,zorder=3)
    ax.annotate(f"{value:.9f}",(value,y),xytext=(7,7),textcoords="offset points",
                fontsize=9,color=color)
ax.set_yticks(list(range(4,-1,-1)),[r[0] for r in records])
ax.set_xlim(7.6268,7.6350);ax.set_ylim(-.55,4.65)
ax.set_xticks([7.627,7.629,7.631,7.633,7.635])
ax.set_xlabel("Upper endpoint of the universal volume ratio")
ax.set_title("Magnified comparison of upper endpoints",loc="left",pad=12)
ax.grid(axis="x",color="#dce3e6",linewidth=.7);ax.set_axisbelow(True)
fig.tight_layout(h_pad=2.0)
(ROOT/"figures").mkdir(exist_ok=True)
fig.savefig(ROOT/"figures/bound_comparison.pdf",bbox_inches="tight")
fig.savefig(ROOT/"figures/bound_comparison.png",dpi=180,bbox_inches="tight")
(ROOT/"figures/plot_data.json").write_text(json.dumps([
    {"label":name,"theta":str(t),"display_upper":v}
    for (name,t),v in zip(records,values)],indent=2)+"\n")
print("Generated bound comparison figure.")

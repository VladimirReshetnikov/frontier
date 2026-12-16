#!/usr/bin/env python3
"""Illustrate the proved inequalities. Floating point is for drawing only."""
from pathlib import Path
from fractions import Fraction
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parents[1]
data = json.loads((root/"verification/new_bound_certificate.json").read_text())
c = {k:float(Fraction(v)) for k,v in data["constants"].items()}
A,b,z,zeta,h,hz,theta = [c[k] for k in ["A","b","z","zeta","h","hz","theta"]]

plt.rcParams.update({
    "font.family":"DejaVu Sans", "font.size":10,
    "axes.titlesize":12, "axes.labelsize":11,
    "axes.spines.top":False, "axes.spines.right":False,
    "pdf.fonttype":42, "ps.fonttype":42,
})
fig, ax = plt.subplots(figsize=(7.7,4.35), constrained_layout=True)
corner = lambda k,s: 2*(A**3*(A-b*s)*(1+s/k)**3)**0.25
s = np.linspace(0,.006,500)
sl = np.linspace(0,z,350)
ax.axvspan(0,zeta,color="#e7e9eb",alpha=.75,label=r"Excluded by $S\geq\zeta$")
ax.plot(s,corner(h,s),color="#b67616",lw=2.2,label="Global coordinate cap")
ax.plot(sl,corner(hz,sl),color="#147080",lw=2.4,label=r"Local coordinate cap ($S\leq z$)")
ax.axhline(theta,color="#923e50",lw=1.5,ls="--",label=r"Required threshold $\theta_*$")
points=[(zeta,corner(hz,zeta),"#147080"),(z,corner(h,z),"#b67616")]
for x,y,color in points:
    ax.scatter([x],[y],s=42,c=color,zorder=8)
    ax.vlines(x,1.635,y,color=color,lw=1,ls=":")
ax.annotate(r"Small-$S$ guarantee",(zeta,corner(hz,zeta)),xytext=(.00275,1.6371),
            arrowprops={"arrowstyle":"-","color":"#147080"},color="#147080")
ax.annotate(r"Large-$S$ guarantee",(z,corner(h,z)),xytext=(.0042,1.63555),
            arrowprops={"arrowstyle":"-","color":"#b67616"},color="#8c5c12")
ax.set_xlim(0,.006)
ax.set_ylim(1.6350,1.63765)
ax.set_xticks([0,zeta,z,.006],[r"$0$",r"$\zeta=0.0022363$",r"$z=0.004$",r"$0.006$"])
ax.set_xlabel(r"Total diagonal deficit $S=\sum_i(d-d_i)$")
ax.set_ylabel("Corner threshold")
ax.ticklabel_format(axis="y",style="plain",useOffset=False)
ax.grid(axis="y",alpha=.19)
ax.legend(loc="upper left",frameon=False,fontsize=8.8)
(root/"figures").mkdir(exist_ok=True)
fig.savefig(root/"figures/deficit_amplification.pdf",metadata={"Title":"Certified diagonal-deficit amplification"})
fig.savefig(root/"figures/deficit_amplification.png",dpi=190)
plt.close(fig)

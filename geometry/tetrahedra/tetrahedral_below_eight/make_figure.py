#!/usr/bin/env python3
"""Create the explanatory contact-contraction figure (not used as proof)."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parent
(root / "figures").mkdir(exist_ok=True)
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "pdf.fonttype": 42})
fig, axes = plt.subplots(1, 2, figsize=(9.2, 4.1), gridspec_kw={"width_ratios": [1, 1.15]})
ax = axes[0]
# An affine projection of four tetrahedron vertices; barycentric operations
# therefore remain exact in this picture.
v = np.array([[0., 1.8], [-1., 0.], [1., 0.], [0.3, -0.6]])
alpha = np.array([.8, .7, .6, .5])
weight = 2 / alpha.sum()
f = v[1:].mean(axis=0)
p = -alpha[0] * v[0] + ((1 + alpha[0]) / 3) * v[1:].sum(axis=0)
c = weight * p + (1 - weight) * f
ax.fill(v[[1, 2, 3], 0], v[[1, 2, 3], 1], color="#d8e6eb", zorder=0)
for i in range(4):
    for j in range(i):
        ax.plot(v[[i, j], 0], v[[i, j], 1], color="#69808b", lw=1.3)
ax.plot([p[0], f[0]], [p[1], f[1]], "--", color="#9e6f52", lw=1.2)
ax.scatter(v[:, 0], v[:, 1], c="#17394a", s=20, zorder=3)
for i, offset in enumerate([(0, 8), (-15, 3), (10, 3), (12, -2)]):
    ax.annotate(r"$v_%d$" % i, v[i], xytext=offset, textcoords="offset points", ha="center")
ax.scatter(*f, c="#17394a", s=27, zorder=4)
ax.scatter(*p, c="#ad6546", s=36, zorder=4)
ax.scatter(*c, c="#147d92", s=36, zorder=4)
ax.annotate(r"$f_0$", f, xytext=(-17, 2), textcoords="offset points")
ax.annotate(r"$p_0$", p, xytext=(-20, -2), textcoords="offset points")
ax.annotate(r"$c_0=tp_0+(1-t)f_0$", c, xytext=(13, -1), textcoords="offset points", fontsize=9)
ax.annotate("", xy=c, xytext=p, arrowprops={"arrowstyle": "->", "color": "#147d92", "lw": 2})
ax.set_aspect("equal")
ax.set_xlim(-1.35, 2.0)
ax.set_ylim(-2.05, 2.15)
ax.axis("off")
ax.set_title("Move a contact point inside the body", loc="left", fontsize=11, color="#17394a", pad=12)

ax = axes[1]
positions = np.arange(4)
ax.bar(positions - .18, alpha, width=.34, color="#ad6546", label=r"Original depths $\alpha_i$")
ax.bar(positions + .18, weight * alpha, width=.34, color="#147d92", label=r"New depths $a_i=t\alpha_i$")
ax.set_xticks(positions, [r"$0$", r"$1$", r"$2$", r"$3$"])
ax.set_xlabel("Point index")
ax.set_ylabel("Designated barycentric depth")
ax.set_ylim(0, 1.07)
ax.set_axisbelow(True)
ax.grid(axis="y", color="#e4e9ec", linewidth=.8)
ax.text(.02, .98, r"$\sum\alpha_i=13/5,\quad t=10/13,\quad\sum a_i=2$",
        transform=ax.transAxes, va="top", fontsize=10)
ax.legend(frameon=False, loc="upper right", bbox_to_anchor=(1.0, .88), fontsize=9)
ax.set_title("The four depths acquire a fixed sum", loc="left", fontsize=11, color="#17394a", pad=12)
fig.tight_layout(w_pad=1.0)
fig.savefig(root / "figures" / "contact_contraction.pdf", bbox_inches="tight")
fig.savefig(root / "figures" / "contact_contraction.png", dpi=160, bbox_inches="tight")
plt.close(fig)

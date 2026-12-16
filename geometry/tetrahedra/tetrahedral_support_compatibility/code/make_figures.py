"""Explanatory plots only; no numerical plot is used in proof acceptance."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parents[1]
out = root / "figures"
out.mkdir(exist_ok=True)
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "pdf.fonttype": 42})

e = np.linspace(.065, .070, 600)
old = 2 * (1-e)**3
new = old + 4 * (3*(.7-e)**2 - 2*e + 2*e**2/3)*e**2/11
chosen = 4455/65536
theta = 1621/1000
fig, (ax, bx) = plt.subplots(1, 2, figsize=(9.3, 3.45), constrained_layout=True)
ax.plot(e, old, color="#798897", label=r"Former: $2(1-e)^3$")
ax.plot(e, new, color="#176D8A", lw=2, label=r"Capped contacts: $F(e)$")
ax.axhline(theta, color="#B56D2D", ls="--", lw=1.2, label=r"Target $1.621$")
ax.axvline(chosen, color="#176D8A", ls=":", lw=1)
ax.set(xlabel=r"Retained gap $e$", ylabel=r"Authorized threshold $\theta$",
       title="The stronger depth estimate")
ax.legend(frameon=False, loc="upper right", fontsize=8)
ax.grid(alpha=.15)

names = ["Reflected report", "Retained report", "Analytic transfer", "New full certificate"]
ths = np.array([319/200, 81/50, 16201/10000, 1621/1000])
bounds = 9 / np.cbrt(ths)
colors = ["#A3ADB7", "#798897", "#42A6B5", "#176D8A"]
for j, (b, color) in enumerate(zip(bounds, colors)):
    bx.hlines(j, 7.659, b, color=color, lw=4)
    bx.plot(b, j, "o", color=color, ms=5)
    bx.text(b+.0007, j, f"{b:.9f}", va="center", fontsize=8)
bx.set_yticks(range(4), names)
bx.invert_yaxis()
bx.set(xlim=(7.659, 7.724), xlabel="Upper endpoint (zoomed scale)",
       title="The numerical gain remains small")
bx.grid(axis="x", alpha=.15)
fig.savefig(out / "depth_gap_and_bounds.pdf")
fig.savefig(out / "depth_gap_and_bounds.png", dpi=180)
plt.close(fig)

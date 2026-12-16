#!/usr/bin/env python3
"""Generate the paper's two-panel scientific figure.

Requires Python 3, NumPy, SciPy, and Matplotlib. Run from any directory:
    python3 make_figures.py

The numerical curves illustrate proved estimates. They are not the exact-
arithmetic certificate and are not used to establish the theorem. The output
PDF is vector graphics; its PNG companion is provided for convenient review.
"""
from pathlib import Path
import json

import numpy as np
from scipy.optimize import brentq
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FormatStrFormatter

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "figures"
OUT.mkdir(parents=True, exist_ok=True)

R = 7673 / 2500
B_LOWER = 92431 / 20000
CERTIFIED_MARGIN = 0.000269
BLUE = "#245C7A"
ORANGE = "#B56A30"
GREEN = "#3A816C"
INK = "#20333D"
MUTED = "#667781"
GRID = "#DEE5E9"


def contact_product(epsilon):
    """Maximum of the report's finite-tilt product over its tilt parameter."""
    return 4 / (27 * (epsilon + 1 / 3) * (2 / 3 - epsilon) ** 2)


def epsilon_of_L(L):
    if L == 3:
        return 0.0
    rho = (L / 3) ** 3
    return brentq(lambda e: contact_product(e) - rho, 0.0, 1 / 3,
                  xtol=5e-15, rtol=1e-14)


def parameters(L):
    epsilon = epsilon_of_L(L)
    rho = (L / 3) ** 3
    gamma = (2 / 3 - epsilon) * (np.sqrt(rho) - 1)
    return epsilon, rho, gamma


def comparison_F(L):
    epsilon, _, gamma = parameters(float(L))
    return L * (B_LOWER / 3 + epsilon * (B_LOWER - 3 * L)
                + 2 * gamma * (L - B_LOWER))


def piecewise_estimate(t, epsilon, rho):
    t = np.asarray(t)
    t0 = (2 / 3 - epsilon) / (2 * (epsilon + 1 / 3))
    t1 = rho ** (-1 / 2)
    return np.where(
        t <= t0,
        epsilon * (1 - t),
        np.where(t <= t1,
                 (t + 2) / 3 - np.cbrt(t / rho),
                 2 / 3 * (1 - t)))


plt.rcParams.update({
    "font.family": "DejaVu Serif",
    "font.size": 9.3,
    "mathtext.fontset": "dejavuserif",
    "axes.titlesize": 10.3,
    "axes.labelsize": 9.4,
    "axes.titlepad": 10,
    "axes.edgecolor": MUTED,
    "axes.labelcolor": INK,
    "text.color": INK,
    "xtick.color": MUTED,
    "ytick.color": MUTED,
    "xtick.labelsize": 8.3,
    "ytick.labelsize": 8.3,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 0.7,
    "grid.color": GRID,
    "grid.linewidth": 0.55,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "savefig.facecolor": "white",
})

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.5, 3.55))
fig.subplots_adjust(left=0.081, right=0.985, bottom=0.205, top=0.855,
                    wspace=0.31)

epsilon, rho, gamma = parameters(R)
theta = np.linspace(1, 3, 1201)
affine = epsilon * (3 - theta) + gamma * (theta - 2)
t = np.linspace(0, 1, 1001)
t0 = (2 / 3 - epsilon) / (2 * (epsilon + 1 / 3))
t1 = rho ** (-1 / 2)

ax1.axhline(epsilon, color=ORANGE, linewidth=1.45,
            linestyle=(0, (4, 2)), label=r"Uniform estimate $\varepsilon$")
ax1.plot(theta, affine, color=BLUE, linewidth=1.8,
         label=r"Affine majorant $D(\theta)$")
ax1.plot(2 + t, piecewise_estimate(t, epsilon, rho), color=GREEN,
         linewidth=2.1, label=r"Piecewise estimate ($\theta\geq2$)")
ax1.scatter([2 + t0, 2 + t1],
            piecewise_estimate(np.array([t0, t1]), epsilon, rho),
            color=GREEN, s=14, zorder=5)
ax1.axvline(2, color=GRID, linewidth=0.8, zorder=0)
ax1.set(xlim=(1, 3), ylim=(-0.005, 0.205), xlabel=r"Direction parameter $\theta$",
        ylabel="Normalized support deficit")
ax1.set_xticks([1, 1.5, 2, 2.5, 3])
ax1.set_yticks([0, 0.05, 0.10, 0.15, 0.20])
ax1.yaxis.set_major_formatter(FormatStrFormatter("%.2f"))
ax1.grid(axis="y", zorder=0)
ax1.set_title("(a) Directional centroid estimate", loc="left")
ax1.legend(loc="upper right", fontsize=7.45, frameon=False,
           handlelength=2.1, handletextpad=0.55, labelspacing=0.55,
           borderaxespad=0.45)
ax1.text(0.02, 0.045, r"$L=R=3.0692$", transform=ax1.transAxes,
         fontsize=8.2, color=MUTED)

# A mildly nonuniform grid resolves the square-root behavior at L=3.
unit = np.linspace(0, 1, 1301)
Ls = 3 + (R - 3) * unit**2
Fs = np.array([comparison_F(L) for L in Ls])
FR = comparison_F(R)
ax2.plot(Ls, Fs, color=BLUE, linewidth=1.85, label=r"$F(L)$")
ax2.axhline(R, color=ORANGE, linewidth=1.4, linestyle=(0, (4, 2)),
            label=r"Contradiction threshold $R$")
ax2.scatter([3, R], [B_LOWER, FR], color=BLUE, s=19, zorder=5)
ax2.set(xlim=(2.998, R + 0.002), ylim=(2.98, 4.78), xlabel=r"Opposite scale $L$",
        ylabel=r"Lower comparison $F(L)$")
ax2.set_xticks([3, 3.02, 3.04, 3.06])
ax2.xaxis.set_major_formatter(FormatStrFormatter("%.2f"))
ax2.set_yticks([3, 3.5, 4, 4.5])
ax2.grid(axis="y", zorder=0)
ax2.set_title("(b) The comparison stays above $R$", loc="left")
ax2.annotate(r"$F(3)=b$", xy=(3, B_LOWER), xytext=(3.004, 4.62),
             fontsize=8.3, color=BLUE)
ax2.legend(loc="lower left", bbox_to_anchor=(0.015, 0.09), frameon=False,
           fontsize=7.8, handlelength=2.0, labelspacing=0.5)

# Endpoint inset: plot the gap, so the strict margin is legible without
# distorting the main scale. The dashed line is a certified lower margin.
ins = ax2.inset_axes([0.43, 0.49, 0.53, 0.40])
distance = np.linspace(20, 0, 301)
near_L = R - distance * 1e-6
near_gap = np.array([comparison_F(L) - R for L in near_L])
ins.plot(distance, near_gap * 1e4, color=BLUE, linewidth=1.35)
ins.axhline(CERTIFIED_MARGIN * 1e4, color=ORANGE, linewidth=0.95,
            linestyle=(0, (3, 2)))
ins.scatter([0], [(FR - R) * 1e4], color=BLUE, s=15, zorder=5)
ins.set(xlim=(20.7, -0.7), ylim=(2.30, 5.95))
ins.set_xticks([20, 10, 0])
ins.set_yticks([3, 4, 5])
ins.tick_params(labelsize=6.5, pad=2, length=2)
ins.set_xlabel(r"$10^6(R-L)$", fontsize=7, labelpad=1.5)
ins.set_ylabel(r"$10^4(F(L)-R)$", fontsize=7, labelpad=1.5)
ins.set_title("Endpoint gap", fontsize=7.6, pad=4)
ins.grid(axis="y", linewidth=0.4)
ins.text(19, 2.43, "certified: > 2.69", color=ORANGE, fontsize=6.3)
ax2.text(0.98, -0.22, r"$F(R)-R>0.000269$", ha="right",
         transform=ax2.transAxes, color=INK, fontsize=8.3)

fig.text(0.5, 0.035,
         "Numerical illustration; the proof and its constants are certified separately.",
         ha="center", fontsize=7.8, color=MUTED)
fig.savefig(OUT / "directional_refinement.pdf")
fig.savefig(OUT / "directional_refinement.png", dpi=240)
plt.close(fig)

values = {
    "purpose": "Numerical illustration, not an arithmetic certificate",
    "R": R,
    "b": B_LOWER,
    "rho_R": rho,
    "epsilon_R": epsilon,
    "gamma_R": gamma,
    "t0_R": t0,
    "t1_R": t1,
    "F_R": FR,
    "numerical_endpoint_gap": FR - R,
    "displayed_certified_margin": CERTIFIED_MARGIN,
    "sampled_minimum_F": float(Fs.min()),
    "sampled_argmin_L": float(Ls[np.argmin(Fs)]),
}
(OUT / "figure_values.json").write_text(json.dumps(values, indent=2) + "\n")
print(json.dumps(values, indent=2))
print("Created figures/directional_refinement.pdf and its PNG companion.")

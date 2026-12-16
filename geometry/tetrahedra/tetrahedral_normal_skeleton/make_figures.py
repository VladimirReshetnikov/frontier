#!/usr/bin/env python3
"""Generate the paper's two-panel scientific figure.

Requires Python 3, NumPy, SciPy, and Matplotlib:
    python3 make_figures.py

The curves numerically illustrate the proved analytic inequalities. All theorem
certificates are verified separately in exact rational arithmetic by verify.py.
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

BLUE = "#1B4F72"
TEAL = "#217A6B"
ORANGE = "#B85D19"
CRIMSON = "#922B21"
INK = "#1D2D38"
MUTED = "#5D6D7E"
GRID = "#DCE3E8"

R_STAR = 1929.0 / 625.0      # 3.0864
ALPHA_STAR = 9.0 / 250.0     # 0.036
SIG_STAR = 1.0 - 3.0 * ALPHA_STAR
H_MIN = 145539.0 / 20000.0
KA = 959.0 / 500.0
KC = 3239.0 / 1000.0
ETA_AP = 35971.0 / 10000.0
ETA_CP = 307739.0 / 50000.0
ETA_AW0 = 29507.0 / 50000.0
ETA_CW0 = -14883.0 / 50000.0

V_P = np.array([[1., 1., 1.], [1., -1., -1.], [-1., 1., -1.], [-1., -1., 1.]])


def build_W(alpha):
    s = 1.0 - 3.0 * alpha
    return np.array([
        [(3 - 8 * alpha) / s, (-1 + 4 * alpha) / s, (-1 + 4 * alpha) / s],
        [(-1 + 4 * alpha) / s, (3 - 8 * alpha) / s, (-1 + 4 * alpha) / s],
        [(-1 + 4 * alpha) / s, (-1 + 4 * alpha) / s, (3 - 8 * alpha) / s],
        [-1.0 / s, -1.0 / s, -1.0 / s],
    ])


def Cmax(e):
    return 4.0 / ((1.0 + 3.0 * e) * (2.0 - 3.0 * e) ** 2)


def B_opp_baseline(L, target=R_STAR):
    if L == 3.0:
        return target
    rho = (L / 3.0) ** 3
    e = brentq(lambda x: Cmax(x) - rho, 0.0, 1.0 / 6.0 - 1e-15)
    g = (2.0 / 3.0 - e) * (np.sqrt(rho) - 1.0)
    return (target / L + (3.0 * e - 2.0 * g) * L) / (1.0 / 3.0 + e - 2.0 * g)


def get_M_cap(L, B):
    a0 = 0.06
    h_cap = (432.0 * (1.0 - 3.0 * a0)) ** (1.0 / 3.0)
    amax = ((1 - 2 * a0) * (4 * B - 1) + a0 * (8 * L - 2)
            + 9 * (1 - 3 * a0) - 3 * h_cap) / (4 * (1 - 3 * a0))
    return min(1.0, (1.0 + amax) / L)


def r_opp_capped(L, B):
    if L == 3.0:
        return B
    rho = (L / 3.0) ** 3
    e = brentq(lambda x: Cmax(x) - rho, 0.0, 1.0 / 6.0 - 1e-15)
    eta = 2.0 / 3.0 - e
    M = get_M_cap(L, B)
    z_star = brentq(lambda z: (z / rho) ** (1.0 / 3.0) - (1.0 - M * (1.0 - z)), 0.4, 1.0)
    sigma = (1.0 - M * (1.0 - z_star) - eta) / z_star
    lam = eta + 2.0 * sigma - 1.0
    c = 2.0 * sigma - eta
    return L * (lam * B - c * L)


def B_opp_capped(L, target=R_STAR):
    return brentq(lambda B: r_opp_capped(L, B) - target, 4.45, 5.2)


def Phi_val(L, B):
    H_bar = B + 3.0 - ALPHA_STAR * (2.0 * B + 9.0 - 3.0 * L)
    c_L = ETA_CP + ETA_AW0 + 1.5 * ETA_CW0
    c_B = ETA_AP + ETA_AW0 + 0.5 * ETA_CW0
    return c_L * L + c_B * B - 0.25 * H_bar * (KA * B + KC * L)


def B_star_max(L, target=R_STAR):
    return brentq(lambda B: Phi_val(L, B) - target, 4.4, 5.2)


def B_tilted_floor(L):
    return brentq(lambda B: (2.0 * B + 9.0 - 3.0 * L) * (B + 3.0 * L) ** 2 - 1728.0, 3.5, 5.5)


plt.rcParams.update({
    "font.family": "DejaVu Serif",
    "font.size": 9.0,
    "mathtext.fontset": "dejavuserif",
    "axes.titlesize": 9.8,
    "axes.labelsize": 9.0,
    "axes.titlepad": 8,
    "axes.edgecolor": MUTED,
    "axes.labelcolor": INK,
    "text.color": INK,
    "xtick.color": MUTED,
    "ytick.color": MUTED,
    "xtick.labelsize": 8.2,
    "ytick.labelsize": 8.2,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 0.75,
    "grid.color": GRID,
    "grid.linewidth": 0.55,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "savefig.facecolor": "white",
})

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.6, 3.55))
fig.subplots_adjust(left=0.078, right=0.985, bottom=0.185, top=0.875, wspace=0.28)

# Panel (a): Opposite arc of N_1(P), t in [0, 1]
W_star = build_W(ALPHA_STAR)
W_zero = build_W(0.0)
ts = np.linspace(0.0, 1.0, 601)
fg_curve = []
lm_curve = []
for t in ts:
    u = (1.0 - t) * (-V_P[0]) + t * (-V_P[1])
    vals_W = np.sort(W_star @ u)
    a_W = -vals_W[0]
    V1, V2, V3 = vals_W[1] + a_W, vals_W[2] + a_W, vals_W[3] + a_W
    vals_P = np.sort(V_P @ u)
    a_P, c_P = -vals_P[0], vals_P[3]
    vals_W0 = np.sort(W_zero @ u)
    a_W0, c_W0 = -vals_W0[0], vals_W0[3]
    C0 = KA * a_P + KC * c_P - a_W
    fg_curve.append((H_MIN / 4.0) * ((V1 + C0) * (V2 + C0) * (V3 + C0)) ** (1.0 / 3.0))
    lm_curve.append(ETA_AP * a_P + ETA_CP * c_P + ETA_AW0 * a_W0 + ETA_CW0 * c_W0)

fg_curve = np.array(fg_curve)
lm_curve = np.array(lm_curve)
t_bps = [0.0, 0.5, 125.0 / 241.0, 1.0]

ax1.plot(ts, fg_curve, color=BLUE, linewidth=1.95,
         label=r"Concave star term $\mathcal{G}_1(u(t))$")
ax1.plot(ts, lm_curve, color=ORANGE, linewidth=1.45, linestyle=(0, (4, 2)),
         label=r"4-basis minorant $\mathcal{L}_1(u(t))$")
ax1.fill_between(ts, lm_curve, fg_curve, color=BLUE, alpha=0.10)
for tb in [0.5, 125.0 / 241.0]:
    ax1.axvline(tb, color=GRID, linewidth=0.85, linestyle=":", zorder=0)
bp_idx = [np.argmin(np.abs(ts - tb)) for tb in t_bps]
ax1.scatter([ts[i] for i in bp_idx], [fg_curve[i] for i in bp_idx],
            color=BLUE, s=16, zorder=5)
ax1.set(xlim=(-0.02, 1.02), ylim=(10.4, 20.0),
        xlabel=r"Opposite normal-skeleton parameter $t$",
        ylabel="Unnormalized support value")
ax1.set_xticks([0.0, 0.25, 0.50, 0.75, 1.00])
ax1.grid(axis="y", zorder=0)
ax1.set_title(r"(a) Exact minorant on $\widetilde{\mathcal{N}}_1(P)$", loc="left")
ax1.legend(loc="upper center", fontsize=7.6, frameon=False, handlelength=2.1)
ax1.text(0.542, 10.78, r"$t=\frac{1}{2},\,\frac{125}{241}$", fontsize=7.6, color=MUTED)

# Panel (b): Crossover in (L, B) plane
Ls = np.linspace(3.065, 3.089, 161)
B_base_curve = np.array([B_opp_baseline(L) for L in Ls])
B_cap_curve = np.array([B_opp_capped(L) for L in Ls])
B_star_curve = np.array([B_star_max(L) for L in Ls])
B_floor_curve = np.array([B_tilted_floor(L) for L in Ls])

ax2.fill_between(Ls, B_cap_curve, 4.86, color=BLUE, alpha=0.09,
                 label=r"Excluded by capped $T$ ($r>R_*$)")
ax2.fill_between(Ls, B_floor_curve, B_star_curve, color=TEAL, alpha=0.12,
                 label=r"Excluded by 4-star $\Phi>R_*$")
ax2.plot(Ls, B_base_curve, color=MUTED, linewidth=1.2, linestyle=(0, (3, 2)),
         label=r"Uncapped $T$ threshold")
ax2.plot(Ls, B_cap_curve, color=BLUE, linewidth=1.85)
ax2.plot(Ls, B_star_curve, color=TEAL, linewidth=1.85)
ax2.plot(Ls, B_floor_curve, color=CRIMSON, linewidth=1.25, linestyle="-.",
         label=r"Tilted-star floor $B_{\min}(L)$")
ax2.axvline(R_STAR, color=ORANGE, linewidth=1.25, linestyle=":")
ax2.scatter([R_STAR], [4.7759], color=ORANGE, s=22, zorder=6)
ax2.annotate(r"$R_*=3.0864$", xy=(R_STAR, 4.7759), xytext=(3.0735, 4.828),
             arrowprops=dict(arrowstyle="->", color=ORANGE, lw=0.8),
             fontsize=8.0, color=ORANGE)

ax2.set(xlim=(3.065, 3.089), ylim=(4.60, 4.855),
        xlabel=r"Opposite-enclosure scale $L$",
        ylabel=r"Width mixed volume $B$")
ax2.xaxis.set_major_formatter(FormatStrFormatter("%.3f"))
ax2.yaxis.set_major_formatter(FormatStrFormatter("%.2f"))
ax2.set_xticks([3.066, 3.074, 3.082, 3.088])
ax2.grid(axis="y", zorder=0)
ax2.set_title(r"(b) Complete $(L,B)$ exclusion for $r\leq R_*$", loc="left")
ax2.legend(loc="lower left", fontsize=7.1, frameon=True, facecolor="white",
           edgecolor="none", framealpha=0.88, handlelength=1.9, labelspacing=0.38)

fig.text(0.5, 0.025,
         "Illustrative plots of proved analytic bounds; all theorem inequalities are certified in exact rational arithmetic.",
         ha="center", fontsize=7.6, color=MUTED)

fig.savefig(OUT / "normal_skeleton_crossover.pdf")
fig.savefig(OUT / "normal_skeleton_crossover.png", dpi=300)
plt.close(fig)

summary = {
    "R_star": R_STAR,
    "upper_bound_exact": "5625/643",
    "upper_bound_float": 27.0 / R_STAR,
    "min_sampled_minorant_gap_opp_arc": float(np.min(fg_curve - lm_curve)),
    "B_cap_at_R_star": float(B_opp_capped(R_STAR)),
    "B_star_at_R_star": float(B_star_max(R_STAR)),
}
(OUT / "figure_values.json").write_text(json.dumps(summary, indent=2) + "\n")
print(json.dumps(summary, indent=2))

#!/usr/bin/env python3
"""Generate analytic figures; these are not timing or fast-kernel experiments."""
from pathlib import Path
from math import comb, log2, floor
import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
FIG = ROOT / "figures"
FIG.mkdir(exist_ok=True)
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 10,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.labelcolor": "#173144", "text.color": "#173144",
    "axes.titleweight": "semibold", "pdf.fonttype": 42,
    "savefig.bbox": "tight",
})
teal, orange, ink = "#087E8B", "#CE6B30", "#173144"

def h(a):
    return -a * log2(a) - (1-a) * log2(1-a)

# Exact integer binomial sums, normalized only for display.
s, d = 120, 31
budget_numer = 0
residual_numer = (d+1)**s
rows = []
for k in range(s+1):
    budget_numer += comb(s, k)
    residual_numer -= comb(s, k) * d**(s-k)
    rows.append({
        "s": s, "d": d, "k": k,
        "cutoff_fraction": k/s,
        "cache_fraction": budget_numer / 2**s,
        "residual_fraction": residual_numer / (d+1)**s,
        "cache_numerator": str(budget_numer),
        "cache_denominator": str(2**s),
        "residual_numerator": str(residual_numer),
        "residual_denominator": str((d+1)**s),
    })
with (FIG / "cache_profile_data.csv").open("w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=list(rows[0]))
    writer.writeheader(); writer.writerows(rows)

fig, ax = plt.subplots(figsize=(7.8, 4.15))
selected = [r for r in rows if r["cutoff_fraction"] <= .65 and r["residual_fraction"] > 0]
ax.semilogy([r["cutoff_fraction"] for r in selected],
            [r["cache_fraction"] for r in selected], color=teal,
            lw=2.2, label=r"Stored groups / $H$")
ax.semilogy([r["cutoff_fraction"] for r in selected],
            [r["residual_fraction"] for r in selected], color=orange,
            lw=2.2, label=r"Remaining input mass / $E$")
ax.axvline(1/32, color=ink, alpha=.4, ls=":", lw=1)
ax.axvline(.5, color=ink, alpha=.4, ls=":", lw=1)
ax.axvline(.4, color=ink, alpha=.6, ls="--", lw=1)
for key, color in [("cache_fraction", teal), ("residual_fraction", orange)]:
    ax.scatter([.4], [rows[48][key]], color=color, zorder=5, s=35)
ax.text(.035, 2e-68, r"$p=1/32$", fontsize=9)
ax.text(.505, 2e-68, r"$1/2$", fontsize=9)
ax.text(.405, 2e-68, r"$a=2/5$", fontsize=9)
ax.set(xlim=(0, .65), ylim=(1e-70, 2),
       xlabel=r"Cutoff $k/s$ (all groups of weight at most $k$ are stored)",
       ylabel="Exact fraction (logarithmic scale)",
       title=r"Different label and input distributions: $d=31$, $s=120$")
ax.grid(axis="y", alpha=.16)
ax.legend(loc="upper left", frameon=False)
fig.tight_layout()
fig.savefig(FIG / "cache_profile.pdf")
fig.savefig(FIG / "cache_profile.png", dpi=170)
plt.close(fig)

B = h(.4) + .6*log2(31) - 1
ks = [i/1500 for i in range(451)]
before = [max(4*k, .5) for k in ks]
after = [max(B*k, .5) for k in ks]
fig, ax = plt.subplots(figsize=(7.8, 4.1))
ax.fill_between(ks, after, before, color=teal, alpha=.11,
                label="Proved reduction in exponent")
ax.plot(ks, before, lw=2.3, color=orange, label="Without summaries")
ax.plot(ks, after, lw=2.3, color=teal, label="With the cutoff summaries")
ax.axvline(1/6, color=ink, ls="--", lw=1, alpha=.6)
ax.scatter([1/6, 1/6], [2/3, .5], color=[orange, teal], zorder=5)
ax.annotate(r"$\kappa=1/6$: $2/3\ \to\ 1/2$", xy=(1/6, 2/3),
            xytext=(.185, .76), fontsize=10,
            arrowprops={"arrowstyle": "-", "color": ink, "lw": .8})
ax.set(xlim=(0, .30), ylim=(.44, 1.24),
       xlabel=r"Compression scale $\kappa$, where $s=\lfloor\kappa\log_2 t\rfloor$",
       ylabel=r"Optimal exponent of $t$ in cost / $H$",
       title=r"A cache-sensitive phase law for the same fixed local kernel")
ax.grid(alpha=.15)
ax.legend(loc="upper left", frameon=False)
fig.tight_layout()
fig.savefig(FIG / "exponent_phase.pdf")
fig.savefig(FIG / "exponent_phase.png", dpi=170)
plt.close(fig)
with (FIG / "exponent_phase_data.csv").open("w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["kappa", "uncached_exponent", "cached_exponent"])
    writer.writerows(zip(ks, before, after))
print("Wrote two vector PDF figures, PNG previews, and exact/formula data.")

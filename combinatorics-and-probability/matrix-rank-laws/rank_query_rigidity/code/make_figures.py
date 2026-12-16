#!/usr/bin/env python3
"""Render publication figures and tables from exact rational formulas.

Run from any directory. Requires matplotlib; the mathematical verifiers do not.
No random sampling or network access is used.
"""
from fractions import Fraction
from math import prod
from pathlib import Path
import csv
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
FIGURES = ROOT / "figures"
DATA.mkdir(exist_ok=True)
FIGURES.mkdir(exist_ok=True)


def gaussian(q, n, r):
    if not 0 <= r <= n:
        return 0
    value = prod((Fraction(q ** (n - i) - 1, q ** (r - i) - 1)
                  for i in range(r)), start=Fraction(1))
    assert value.denominator == 1
    return value.numerator


def constant(q, k):
    return prod(1 + q ** i for i in range(1, k))


def finite_coefficient(q, k, n):
    if n == k:
        return Fraction(0)
    correction = sum((Fraction(q ** ((k-j)*(k-j-1)//2)
                               * gaussian(q, k, j) * (q ** (k-j)-1),
                               q ** (n-j)-1)
                      for j in range(k) if (k-j) % 2 == 0), Fraction(0))
    return constant(q, k) - correction


def diameter(q, a, b, k):
    return Fraction(gaussian(q, a, k), q ** (b*k)) * finite_coefficient(q, k, a)


def envelope(q, k):
    gl = prod(q ** k - q ** i for i in range(k))
    return Fraction(constant(q, k), gl)


def save_figure(fig, name):
    fig.savefig(FIGURES / (name + ".pdf"), bbox_inches="tight",
                metadata={"Title": name.replace("_", " "),
                          "Author": "Research note prepared for Vladimir Reshetnikov"})
    fig.savefig(FIGURES / (name + ".png"), dpi=200, bbox_inches="tight")
    plt.close(fig)


plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 10,
    "axes.labelsize": 10, "axes.titlesize": 11,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": "#546475", "text.color": "#1b2c40",
    "axes.labelcolor": "#1b2c40", "xtick.color": "#33465c",
    "ytick.color": "#33465c", "legend.frameon": False,
    "pdf.fonttype": 42, "ps.fonttype": 42,
})
BLUE, ORANGE, TEAL = "#2c5c85", "#c45e35", "#28847a"

# F16 example. The exact verifier independently computes these counts.
counts0 = [30, 225, 0, 0, 1]
counts1 = [86, 135, 35, 0, 0]
fig, ax = plt.subplots(figsize=(7.4, 3.7), layout="constrained")
width = 0.35
xs = list(range(5))
for offset, counts, color, label in [
    (-width/2, counts0, BLUE, r"$L_0(x)=ax+bx^2$"),
    (width/2, counts1, ORANGE, r"$L_1(x)=x^4+ax+bx^2$"),
]:
    bars = ax.bar([x+offset for x in xs], [c/256 for c in counts], width,
                  color=color, label=label, zorder=3)
    for bar, count in zip(bars, counts):
        if count:
            ax.text(bar.get_x()+bar.get_width()/2, bar.get_height()+0.018,
                    str(count), ha="center", va="bottom", fontsize=9)
ax.set(xlabel="Nullity (dimension of the kernel)", ylabel="Probability",
       xticks=xs, ylim=(0, 1.04))
ax.grid(axis="y", color="#dfe6ec", linewidth=0.7, zorder=0)
ax.legend(loc="upper right", fontsize=10)
ax.text(0.98, 0.66, "Total variation = 91/256\nLabels give counts out of 256",
        ha="right", va="top", transform=ax.transAxes, fontsize=9.5)
save_figure(fig, "f16_distributions")

# Exact diameter versus k, plus a finite-size ratio that exposes the correction.
ks = list(range(1, 11))
fig, (ax, bx) = plt.subplots(1, 2, figsize=(8.0, 3.55), layout="constrained",
                            gridspec_kw={"width_ratios": [1.3, 1]})
ax.semilogy(ks, [float(envelope(2, k)) for k in ks], color=BLUE,
            marker="o", markersize=4, label=r"Envelope $T_{2,k}$")
ax.semilogy(ks, [float(diameter(2, k+1, k+1, k)) for k in ks], color=ORANGE,
            marker="s", markersize=3.5, linestyle="--", label=r"$n=k+1$")
ax.semilogy(ks, [float(diameter(2, 12, 12, k)) for k in ks], color=TEAL,
            marker=".", linestyle=":", label=r"$n=12$")
ax.set(xlabel=r"Number of exact moments $k$", ylabel="Total variation diameter",
       title="Exact binary rank uncertainty", xticks=[1, 2, 4, 6, 8, 10])
ax.grid(axis="y", color="#dfe6ec", linewidth=0.6)
ax.legend(fontsize=8.5, loc="lower left")
for offset, color, marker in [(1, ORANGE, "s"), (3, TEAL, "^"), (6, BLUE, "o")]:
    bx.plot(ks, [float(diameter(2, k+offset, k+offset, k)/envelope(2, k))
                 for k in ks], color=color, marker=marker, markersize=3.5,
            label=rf"$n=k+{offset}$")
bx.axhline(1, color="#8a9aaa", linewidth=0.8, linestyle=":")
bx.set(xlabel=r"Number of exact moments $k$", ylabel=r"Diameter / $T_{2,k}$",
       title="Finite-size correction", ylim=(0.2, 1.04), xticks=[1, 2, 4, 6, 8, 10])
bx.grid(axis="y", color="#dfe6ec", linewidth=0.6)
bx.legend(fontsize=8.5, loc="center right")
save_figure(fig, "diameter")

# Export exact tabular data for reproduction independently of the plot files.
rows = []
for k in ks:
    limit = envelope(2, k)
    rows.append({"q": 2, "k": k, "envelope_exact": str(limit),
                 "envelope_decimal": format(float(limit), ".12g"),
                 "n_equals_k_plus_1_exact": str(diameter(2, k+1, k+1, k)),
                 "n_equals_12_exact": str(diameter(2, 12, 12, k))})
with (DATA / "diameters.csv").open("w", newline="") as out:
    writer = csv.DictWriter(out, fieldnames=list(rows[0]))
    writer.writeheader()
    writer.writerows(rows)

def tex_number(value):
    decimal = float(value)
    if decimal >= 0.001:
        return f"{decimal:.9g}"
    mantissa, exponent = f"{decimal:.6e}".split("e")
    return mantissa.rstrip("0").rstrip(".") + r"\times10^{" + str(int(exponent)) + "}"

table = [r"\begin{tabular}{rr}", r"\toprule",
         r"Retained moments $k$ & Upper envelope $T_{2,k}$ \\", r"\midrule"]
for k in (1, 2, 3, 4, 6, 8, 10):
    table.append(str(k) + " & $" + tex_number(envelope(2, k)) + r"$ \\")
table.extend([r"\bottomrule", r"\end{tabular}"])
(DATA / "diameter_table.tex").write_text("\n".join(table)+"\n")
print(json.dumps({"status": "figures and exact tables generated", "figures":
                  ["figures/f16_distributions.pdf", "figures/diameter.pdf"],
                  "table": "data/diameters.csv"}, indent=2))

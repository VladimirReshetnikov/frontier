#!/usr/bin/env python3
"""Reproduce the two mathematical illustrations; no external data required."""
from pathlib import Path
import math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
import mpmath as mp

OUT = Path(__file__).resolve().parents[1] / "figures"
OUT.mkdir(exist_ok=True)
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 10,
    "pdf.fonttype": 42,
    "axes.spines.top": False, "axes.spines.right": False,
    "savefig.bbox": "tight",
})


def circle_figure():
    fig, axes = plt.subplots(1, 2, figsize=(9.2, 4.0))
    r, h = 1.0, 3.0
    R = math.sqrt(h*h+r*r/4)
    for ax, zoom in zip(axes, [False, True]):
        ax.axvspan(0, 7, color="#e9f0f7", label="Right half-plane")
        ax.add_patch(Circle((0, 0), r, color="#b9ddcc", alpha=.75,
                            label="Known analytic disk"))
        ax.add_patch(Circle((h, 0), R, fill=False, color="#a44326",
                            lw=2.1, label="Cauchy circle"))
        ax.axvline(0, color="#4c5c68", lw=.8)
        ax.axhline(0, color="#4c5c68", lw=.8)
        ax.set_aspect("equal")
        ax.set_xlabel("Real part")
        ax.set_ylabel("Imaginary part")
        if zoom:
            ax.set_xlim(-.22, .25)
            ax.set_ylim(-.60, .60)
            ax.set_title("The left arc stays inside the disk")
            ax.text(-.17, -.48, r"$|z|\leq r/2$"+"\nwhen Re $z\\leq0$", fontsize=9)
        else:
            ax.set_xlim(-1.2, 6.35)
            ax.set_ylim(-3.3, 3.3)
            ax.plot(h, 0, "o", color="#a44326", ms=4)
            ax.text(h+.12, .15, "$h$")
            ax.set_title(r"$r=1,\ h=3,\ R=\sqrt{h^2+r^2/4}$")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=3, frameon=False,
               bbox_to_anchor=(.5, -.08))
    fig.tight_layout()
    fig.savefig(OUT / "cauchy_circle.pdf")
    fig.savefig(OUT / "cauchy_circle.png", dpi=180)
    plt.close(fig)


def packet_figure():
    mp.mp.dps = 110
    n, beta, product_terms = 96, .75, 512
    a = (1-beta)/8
    s = np.linspace(-n/8, n/8, 321)
    u = s/n
    vals = []
    for v in u:
        z = mp.exp(1j * mp.mpf(str(v)))
        p = z**n * mp.fsum(
            mp.mpf(math.comb(n+k-1, k))*(1-z)**k for k in range(n+1)
        )
        vals.append(float(mp.re(p)))
    widths = a * np.arange(1, product_terms+1, dtype=float)**(-1/beta)
    env = np.prod(np.sinc(np.outer(u, widths)/np.pi)**2, axis=1)
    packet = np.array(vals)*env
    err = a*a*(1/8)**2/(3*(2/beta-1))*product_terms**(1-2/beta)
    fig, axes = plt.subplots(2, 1, figsize=(8.2, 4.8),
                              gridspec_kw={"height_ratios":[3,1]})
    ax = axes[0]
    ax.fill_between(s, .75, 1.2, color="#e4f2ea", alpha=.7)
    ax.plot(s, packet, color="#1a6a50", lw=2, label="Normalized packet")
    ax.axhline(.75, color="#a44326", linestyle="--", lw=1.3,
               label="Proved lower bound: 3/4")
    ax.set_ylim(0, 1.22)
    ax.set_xlabel(r"Local time $(t-T)/D$")
    ax.set_ylabel(r"Packet divided by $16^{-96}$")
    ax.set_title("A positive interval despite a fixed gap around zero frequency")
    ax.legend(loc="lower right", frameon=False)
    ax.text(.02, .08, "The local interval has length 24D.\n"
            "The actual amplitude factor is exp(-266.17).",
            transform=ax.transAxes, fontsize=9)
    ax = axes[1]
    for lo, hi in [(-2-1/(4*n), -1+1/(4*n)),
                   (1-1/(4*n), 2+1/(4*n))]:
        ax.axvspan(lo, hi, color="#365c85", alpha=.8)
    ax.axvline(0, color="#555555", lw=.8)
    ax.set_xlim(-2.4, 2.4)
    ax.set_ylim(0, 1)
    ax.set_yticks([])
    ax.set_xlabel(r"Allowed angular frequencies, multiplied by $D$")
    ax.text(0, .5, "No frequencies here", ha="center", va="center", fontsize=9)
    fig.tight_layout()
    fig.savefig(OUT / "positive_packet.pdf")
    fig.savefig(OUT / "positive_packet.png", dpi=180)
    plt.close(fig)
    (OUT / "figure_notes.txt").write_text(
        "The Cauchy circle is drawn from the exact formula in the paper.\n"
        "The packet plot shows n=96, beta=3/4, with 110-digit evaluation.\n"
        f"The envelope uses {product_terms} factors. On this plot, the omitted "
        f"real-product error is at most {err:.12g}, by the tail bound "
        "a^2 u^2 K^(1-2/beta)/(3(2/beta-1)).\n"
        "The plot illustrates one packet; the infinite glued function is "
        "established by the proof, not this numerical picture.\n"
    )


if __name__ == "__main__":
    circle_figure()
    packet_figure()
    print(f"Created figures in {OUT}")

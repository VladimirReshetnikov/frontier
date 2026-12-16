"""Draw the angular orthogonality figure used in the manuscript.

Run with Python, NumPy and Matplotlib. The PDF is written beside this script.
"""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def main():
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8.5,
        "mathtext.fontset": "stix",
        "pdf.fonttype": 42,
        "axes.unicode_minus": True,
    })
    theta = np.linspace(0.0, 2.0 * np.pi, 1201)
    ink = "#233448"
    positive = "#B8D9D3"
    negative = "#E9C4AD"
    figure, axes = plt.subplots(1, 2, figsize=(6.1, 1.92))
    figure.subplots_adjust(left=0.056, right=0.982, bottom=0.22, top=0.77,
                           wspace=0.31)

    for d, ax in zip((2, 3), axes):
        product = np.sin(2.0 * theta) * np.sin(d * theta)
        ax.fill_between(theta, 0, product, where=product >= 0,
                        color=positive, interpolate=True, linewidth=0)
        ax.fill_between(theta, 0, product, where=product < 0,
                        color=negative, interpolate=True, linewidth=0)
        ax.axhline(0, color="#69788A", linewidth=0.68)
        ax.plot(theta, product, color=ink, linewidth=1.15)
        ax.set_xlim(0, 2.0 * np.pi)
        ax.set_ylim(-1.04, 1.04)
        ax.set_xticks(np.linspace(0, 2.0 * np.pi, 5),
                      [r"$0$", r"$\pi/2$", r"$\pi$", r"$3\pi/2$", r"$2\pi$"])
        ax.set_yticks([-1, 0, 1], [r"$-1$", r"$0$", r"$1$"])
        ax.set_xlabel(r"Phase $\theta$", labelpad=1.3, color=ink)
        ax.tick_params(axis="both", length=2.0, pad=2.4, width=0.5, colors=ink)
        for edge in ("top", "right"):
            ax.spines[edge].set_visible(False)
        for edge in ("left", "bottom"):
            ax.spines[edge].set_color("#A8B2BD")
            ax.spines[edge].set_linewidth(0.55)
        integrand = (r"\sin^2(2\theta)" if d == 2
                     else r"\sin(2\theta)\sin(3\theta)")
        value = r"\pi" if d == 2 else "0"
        ax.set_title(r"$\int_0^{2\pi} " + integrand + r"\,d\theta = " + value + "$",
                     pad=6.5, color=ink, fontsize=11.4)

    path = Path(__file__).with_suffix(".pdf")
    figure.savefig(path, format="pdf", metadata={
        "Title": "Angular Fourier coefficients for two comparison gaps",
        "CreationDate": None, "ModDate": None,
    })
    plt.close(figure)


if __name__ == "__main__":
    main()

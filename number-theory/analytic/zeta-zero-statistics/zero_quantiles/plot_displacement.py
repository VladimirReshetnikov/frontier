"""Plot the dimensionless free-mean-minus-cap correction in equations (11)–(13).

Requires NumPy, SciPy and Matplotlib. The interval checks use only the
standard library and are independent of this illustration.
"""
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq


def displacement(tau):
    k = tau / (1 - tau)
    w = brentq(lambda x: np.arctan(np.sqrt(k) / x) / np.sqrt(k)
               - np.arctanh(x), 1e-9, 1 - 1e-12)
    z = w**2
    a = z / k
    high_mean = np.arctanh(w) / w
    low_mean = k * high_mean
    p = (low_mean + 1 / (1 + a)) / (2 * a)
    q = (1 / (1 - z) - high_mean) / (2 * z)
    # The substitution r=1/s puts the upper-band integral on [0,1].
    low_log = quad(lambda r: np.log(r) / (r*r + a), 0, 1)[0]
    high_log = quad(lambda s: -np.log(s) / (1 - z*s*s), 0, 1)[0]
    m = low_mean + high_mean
    moment = (1 + k) * (k*q*low_log + p*high_log) / (p + k*k*q)
    return moment + m * np.log(2 * m / np.pi)


def main():
    mpl.rcParams.update({"font.size": 9, "pdf.fonttype": 42,
                         "axes.spines.top": False, "axes.spines.right": False})
    fig, axes = plt.subplots(1, 2, figsize=(6.6, 2.45), layout="constrained")
    for ax, left, right, point in [(axes[0], 0.0002, 0.019, 0.001),
                                    (axes[1], 0.02, 0.52, 0.5)]:
        t = np.linspace(left, right, 180)
        ax.axhline(0, color="#747C80", linewidth=0.85)
        ax.plot(t, [displacement(tau) for tau in t], color="#135A69", linewidth=2)
        ax.scatter([point], [displacement(point)], s=24, color="#9A481C", zorder=3)
        ax.set(xlabel=r"Mass fraction $\tau$", ylabel=r"Correction $\Delta(\tau)$")
        ax.xaxis.set_major_locator(MaxNLocator(4))
        ax.yaxis.set_major_locator(MaxNLocator(5))
        ax.grid(axis="y", color="#BCCAD1", alpha=0.32, linewidth=0.65)
        ax.tick_params(length=3)
    fig.savefig(Path(__file__).with_name("displacement.pdf"),
                metadata={"Title": "Sign of the arithmetic displacement",
                          "CreationDate": None, "ModDate": None})


if __name__ == "__main__":
    main()

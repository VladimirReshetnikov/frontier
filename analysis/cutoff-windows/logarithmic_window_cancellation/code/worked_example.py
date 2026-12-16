#!/usr/bin/env python3
"""Reproduce the analytic example and publication figures.

The finite bound is evaluated with Fraction arithmetic. The integrals and
two-node realization use high-precision floating point and are illustrations,
not interval certificates or a verification of the infinite analytic theorem.
"""
from pathlib import Path
from fractions import Fraction
from math import comb
import json
import mpmath as mp
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
mp.mp.dps = 80


def sinc(x):
    return mp.sin(x) / x if x else mp.mpf(1)


def kernel(u, n=24):
    return sinc(mp.mpf(u) / n) ** (2 * n)


def fvec(t):
    return mp.matrix([mp.sin(5*t), mp.cos(mp.sqrt(37)*t)])


def main():
    (ROOT / "results").mkdir(exist_ok=True)
    (ROOT / "figures").mkdir(exist_ok=True)
    T, B, n, h = mp.mpf(3000), 2, 24, 48
    computed_n = int(mp.ceil((B + 2) * mp.log(T + 2) / mp.log(4)))
    assert computed_n == n
    # r=4, m=0, C=1, M=5/16.
    bound = Fraction(15, 64) * Fraction(2, 125)**24 + Fraction(6, 4**24)
    bound_mp = mp.mpf(bound.numerator) / bound.denominator
    assert bound < Fraction(2132, 10**17)
    assert bound < Fraction(1, 3000**2)

    breaks = list(range(h+1))
    den = 2 * mp.quad(lambda u: kernel(u), breaks)
    coeffs = [2*mp.quad(lambda u: kernel(u)*mp.cos(omega*u), breaks)/den
              for omega in (mp.mpf(5), mp.sqrt(37))]
    mean = mp.matrix([mp.sin(5*T)*coeffs[0], mp.cos(mp.sqrt(37)*T)*coeffs[1]])
    assert max(abs(x) for x in mean) < bound_mp

    # Realize this numerical mean with two observations.
    # Seek an opposite collinear vector after subtracting the target mean.
    t1 = T
    u1 = fvec(t1) - mean
    def cross(t):
        v = fvec(t) - mean
        return u1[0]*v[1] - u1[1]*v[0]
    node = None
    scan = [T-h + mp.mpf(k)/10 for k in range(20*h+1)]
    for left, right in zip(scan, scan[1:]):
        if cross(left)*cross(right) >= 0:
            continue
        t2 = mp.findroot(cross, (left, right), solver="bisect",
                         tol=mp.mpf("1e-68"), maxsteps=400)
        u2 = fvec(t2) - mean
        if sum(u1[k]*u2[k] for k in range(2)) >= 0:
            continue
        k = max(range(2), key=lambda j: abs(u1[j]-u2[j]))
        w = -u2[k] / (u1[k]-u2[k])
        if 0 < w < 1:
            node = (t2, w)
            break
    if node is None:
        raise RuntimeError("No two-node realization found in the numerical scan")
    t2, w = node
    two_mean = w*fvec(t1) + (1-w)*fvec(t2)
    residual = max(abs(two_mean[j]-mean[j]) for j in range(2))
    assert residual < mp.mpf("1e-60")
    record = {
        "status": "passed",
        "scope": {
            "finite_bound": "exact rational arithmetic",
            "integrals_and_nodes": "80-digit floating-point illustrations; not interval-certified"
        },
        "parameters": {"T": 3000, "B": 2, "r": 4, "m": 0, "C": 1,
                       "M": "5/16", "n": n, "half_width": h},
        "bound_exact": {"numerator": str(bound.numerator), "denominator": str(bound.denominator)},
        "bound_decimal": mp.nstr(bound_mp, 35),
        "requested_tolerance": mp.nstr(T**(-B), 35),
        "normalizing_integral": mp.nstr(den, 40),
        "numerical_average": [mp.nstr(x, 40) for x in mean],
        "two_nodes": [mp.nstr(t1, 45), mp.nstr(t2, 45)],
        "weights": [mp.nstr(w, 45), mp.nstr(1-w, 45)],
        "numerical_compression_residual": mp.nstr(residual, 20)
    }
    (ROOT / "results" / "worked_example.json").write_text(json.dumps(record, indent=2)+"\n")

    plt.rcParams.update({"font.size": 10, "axes.spines.top": False,
                         "axes.spines.right": False, "pdf.fonttype": 42})
    fig, axes = plt.subplots(1, 2, figsize=(11, 3.65), constrained_layout=True)
    xs = np.linspace(-h, h, 1201)
    density = np.sinc(xs/(n*np.pi))**(2*n) / float(den)
    axes[0].fill_between(xs, density, color="#247b88", alpha=.2)
    axes[0].plot(xs, density, color="#1a6875", lw=2)
    axes[0].axvline(-h, color="#8896a1", ls=":", lw=1)
    axes[0].axvline(h, color="#8896a1", ls=":", lw=1)
    axes[0].set(xlabel=r"$u=v-T$", ylabel="Probability density",
                title="An explicit common positive average", xlim=(-h-1, h+1))
    axes[0].text(.97, .94, "$T=3000$, $n=24$\nSupport: $T\\pm48$\nBound: $2.132\\times10^{-14}$",
                 ha="right", va="top", transform=axes[0].transAxes, fontsize=9,
                 bbox={"facecolor": "white", "edgecolor": "none", "alpha": .9})

    degree = 64
    us = np.linspace(-6, 6, 501)
    def rescaled_packet(u):
        u = mp.mpf(float(u))
        z = mp.exp(2j*u/degree)
        p = z**degree * sum(mp.mpf(comb(degree+k-1, k))*(1-z)**k
                            for k in range(degree+1))
        return float(mp.re(p)*sinc(u/(50*degree))**2)
    flat = np.array([rescaled_packet(u) for u in us])
    axes[1].axvspan(-4, 4, color="#247b88", alpha=.12, label="Proved plateau")
    axes[1].plot(us, np.cos(2*us), color="#aab1b8", lw=1, ls="--",
                 label=r"Carrier $\cos(2u)$")
    axes[1].plot(us, flat, color="#5a448d", lw=2, label=r"$8^{64}g_{64}(u)$")
    axes[1].set(xlabel=r"Offset $u$", ylabel="Rescaled value",
                title="Positive without a zero frequency",
                xlim=(-6, 6), ylim=(-1.15, 1.42))
    axes[1].legend(loc="lower center", fontsize=8, frameon=False)
    axes[1].text(.5, .93, r"Actual plateau scale: $8^{-64}$",
                 transform=axes[1].transAxes, ha="center", fontsize=9)
    fig.savefig(ROOT / "figures" / "averaging_rule.pdf")
    fig.savefig(ROOT / "figures" / "averaging_rule.png", dpi=180)
    plt.close(fig)
    print(json.dumps(record, indent=2))


if __name__ == "__main__":
    main()

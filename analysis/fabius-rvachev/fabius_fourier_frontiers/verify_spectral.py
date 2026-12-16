#!/usr/bin/env python3
"""Exact finite spectral checks and floating point illustrations.

The Fraction checks are exact. Quadrature and FFT values are numerical
cross-checks, not interval-certified bounds or substitutes for the proofs.
Run from this directory with Python, NumPy, SciPy, and Matplotlib installed.
"""
from pathlib import Path
from fractions import Fraction as F
import csv
import json
import math
import numpy as np
from scipy.integrate import quad, cumulative_trapezoid
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
FIG = ROOT / 'figures'
FIG.mkdir(exist_ok=True)
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 10,
                     'axes.spines.top': False, 'axes.spines.right': False,
                     'axes.grid': True, 'grid.alpha': .2,
                     'savefig.bbox': 'tight'})
COLORS = ['#006d77', '#b14526', '#294b68', '#aa8a36']


def phi(x):
    x = np.asarray(x, dtype=float)
    ans = np.ones_like(x)
    for j in range(45):
        ans *= np.sinc(x / (2.0 ** j))
    return ans


def rational_coefficients(limit):
    eta, correction = [F(0)] * (limit + 1), [F(0)] * (limit + 1)
    eta[0] = F(1)
    if limit:
        eta[1], correction[1] = F(-1, 3), F(1, 3)
    for k in range(2, limit + 1):
        m = k // 2
        if k % 2:
            eta[k] = -(eta[m] + eta[m + 1]) / 2
            correction[k] = correction[m] + correction[m + 1]
        else:
            eta[k] = eta[m]
            correction[k] = -2 * correction[m]
    return eta, correction


def check_exact_coefficients():
    eta, correction = rational_coefficients(8192)
    exact_count = bound_count = 0
    for n in range(13):
        size = 2 ** n
        signs = np.array([(-1) ** j.bit_count() for j in range(size)], dtype=np.int64)
        autocorrelation = np.correlate(signs, signs, mode='full')[size - 1:]
        for k in range(size + 1):
            finite = F(int(autocorrelation[k]), size) if k < size else F(0)
            assert finite == eta[k] + F(-1, 2) ** n * correction[k]
            exact_count += 1
        for k in range(2 * size + 1):
            finite = F(int(autocorrelation[k]), size) if k < size else F(0)
            assert abs(finite - eta[k]) <= F(k, 3 * size)
            bound_count += 1
    length = 1024
    polynomial = [0] * length
    polynomial[0] = 1
    scale = 1
    while scale < length:
        new = polynomial.copy()
        for k in range(length):
            if k >= scale:
                new[k] -= 2 * polynomial[k - scale]
            if k >= 2 * scale:
                new[k] += polynomial[k - 2 * scale]
        polynomial = new
        scale *= 2
    for k in range(1, length + 1):
        assert 3 * correction[k] == polynomial[k - 1]
    return {'exact_coefficient_identities': exact_count,
            'exact_coefficient_bounds': bound_count,
            'generating_product_coefficients': length}


def energy():
    # E = 1/2 + sum_{j>=0} Phi(j+1/2)^2.
    cutoff = 4096
    value = .5 + np.sum(phi(np.arange(cutoff) + .5) ** 2)
    # Analytic omitted-series bound from any finite sinc prefix.
    m = round(math.log2(math.pi * (cutoff - .5)) + .5)
    log_bound = (m * (m - 1) * math.log(2) - 2 * m * math.log(math.pi)
                 + (1 - 2 * m) * math.log(cutoff - .5) - math.log(2 * m - 1))
    return float(value), math.exp(log_bound)


def check_phase_quadrature(E):
    maximum_relative_error = 0.0
    cases = 0
    for ell in (2., 2.5, 3.):
        for theta in (0., .2, 1., math.pi):
            angular = (theta + 2 * math.pi * np.arange(-8192, 8193)) / ell
            weight = phi(angular / (2 * math.pi)) ** 2 / (ell * E)
            for order in range(7):
                observed = np.sum(weight * angular ** (2 * order))
                expected = 2.0 ** (order * (order + 1))
                relative = abs(observed / expected - 1)
                maximum_relative_error = max(maximum_relative_error, relative)
                assert relative < 2e-12
                cases += 1
    return {'quadrature_cases': cases, 'maximum_relative_error': maximum_relative_error}


def positive_kernel(v, E):
    product = math.exp(-2 * v) / 3
    for j in range(12):
        product *= (-math.expm1(-2 * v * 2 ** j)) ** 2
    log_laplace = 0.
    for j in range(35):
        t = v / 2 ** (j + 1)
        if t > 1e-4:
            log_laplace += math.log(math.sinh(t) / t)
        else:
            log_laplace += t * t / 6 - t ** 4 / 180 + t ** 6 / 2835
    return product * math.exp(2 * log_laplace) / E


def positive_I(z, E):
    def integrand(v):
        # Exact scaling reduces the integral to a positive theta sum on [1,2].
        series = sum(2.0 ** (-k * k + 2 * z * k) * v ** (-2 * k)
                     for k in range(-16, 17))
        return v ** (2 * z) * positive_kernel(v, E) * series
    return quad(integrand, 1., 2., epsabs=2e-14, epsrel=2e-13)[0]


def B_positive(z, E):
    return -2 * math.sin(math.pi * z) * positive_I(z, E) / (math.pi * 2 ** (z * (z + 1)))


def phase_profiles(E, count=8192, span=400, points=41):
    grid = np.arange(count) / count
    shifts = np.arange(-span, span + 1)
    x = (grid[:, None] + shifts[None, :]) / 2
    p = phi(x) ** 2 / (2 * E)
    angular = np.abs(2 * math.pi * x)
    eta_rational, c_rational = rational_coefficients(count // 2)
    eta = np.array([float(z) for z in eta_rational])
    correction = np.array([float(z) for z in c_rational])
    rows = []
    for theta in np.linspace(0., 1., points):
        z = 2. + theta  # Smooth enough at zero for stable Fourier summation.
        periodized = np.sum(p * angular ** (2 * z), axis=1)
        coeff = (np.fft.rfft(periodized) / count).real
        A = 2. ** (z * (z + 1))
        H = (coeff[0] + 2 * np.dot(eta[1:-1], coeff[1:-1])
             + eta[-1] * coeff[-1]) / A
        B2 = (2 * np.dot(correction[1:-1], coeff[1:-1])
              + correction[-1] * coeff[-1]) / A
        B = 4 * B2  # B(z+2)=B(z)/4.
        independent_B = B_positive(float(theta), E)
        assert abs(B - independent_B) < 3e-8
        rows.append({'phase': float(theta), 'H': float(H), 'B_fourier': float(B),
                     'B_positive': independent_B})
    return rows


def figures(E, rows):
    gamma = np.linspace(.5, 2.4, 700)
    beta = np.where(gamma <= 1., np.sqrt(2 * gamma - 1), gamma)
    fig, ax = plt.subplots(figsize=(7.1, 3.8))
    ax.plot(gamma, beta, color=COLORS[0], lw=2.5)
    ax.plot([0., .5], [0., 0.], color=COLORS[0], lw=2.5)
    ax.axvline(1., color=COLORS[1], ls='--', lw=1)
    ax.scatter([.5, 1.], [0., 1.], color=[COLORS[0], COLORS[1]], zorder=5)
    ax.text(.68, .9, r'$\sqrt{2\gamma-1}$', fontsize=12)
    ax.text(1.62, 1.48, r'$\gamma$', fontsize=12)
    ax.set(xlabel=r'Log-square threshold $\gamma=(\log 2)\alpha$',
           ylabel=r'Annular small-value exponent $\beta$', xlim=(0., 2.4), ylim=(-.06, 2.5))
    fig.tight_layout(); fig.savefig(FIG / 'small_value_spectrum.pdf'); plt.close(fig)

    phase = np.array([r['phase'] for r in rows])
    h = np.array([r['H'] for r in rows])
    b = np.array([r['B_positive'] for r in rows])
    fig, axes = plt.subplots(1, 2, figsize=(8., 3.5))
    axes[0].plot(phase, 1e6 * (h - 1), color=COLORS[0], lw=2)
    axes[0].set(xlabel='Fractional phase', ylabel=r'$10^6[H(\theta)-1]$', title='Leading periodic profile')
    axes[1].plot(phase, b, color=COLORS[1], lw=2)
    axes[1].set(xlabel='Fractional phase', ylabel=r'$B(\theta)$', title='First correction on one period')
    fig.tight_layout(); fig.savefig(FIG / 'fractional_profiles.pdf'); plt.close(fig)

    # Symmetric spectral CDFs, positive-frequency half; n=0,4,9,13.
    xmax, steps = 6., 2 ** 20
    x = (np.arange(steps) + .5) * xmax / steps
    base = phi(x) ** 2 / E
    product = np.ones_like(x)
    curves = {}
    for n in range(14):
        if n:
            product *= 1 - np.cos(2 * math.pi * 2 ** n * x)
        if n in (0, 4, 9, 13):
            curves[n] = np.cumsum(2 * base * product) * xmax / steps
    fig, ax = plt.subplots(figsize=(7.1, 3.9))
    for color, (n, cdf) in zip(COLORS, curves.items()):
        take = np.arange(0, steps, 64)
        ax.plot(x[take], cdf[take], color=color, lw=1.5, label=f'n = {n}')
    ax.set(xlabel=r'Rescaled magnitude $|\xi|$', ylabel='Probability up to this magnitude',
           xlim=(0., 1.05), ylim=(0., 1.01))
    ax.legend(frameon=False, loc='lower right')
    fig.tight_layout(); fig.savefig(FIG / 'spectral_cdfs.pdf'); plt.close(fig)
    return {str(n): float(cdf[-1]) for n, cdf in curves.items()}


def main():
    report = {'exact': check_exact_coefficients()}
    E, tail_bound = energy()
    report.update({'energy': E, 'energy_omitted_series_bound': tail_bound,
                   'rounding_note': 'Double precision; the analytic tail bound does not bound rounding.'})
    report['phase_quadrature'] = check_phase_quadrature(E)
    rows = phase_profiles(E)
    # An independent resolution check at the phases used in the paper.
    coarse = phase_profiles(E, count=4096, span=400, points=5)
    shorter = phase_profiles(E, count=4096, span=200, points=5)
    larger = phase_profiles(E, count=4096, span=800, points=5)
    report['profile_resolution_difference'] = max(
        abs(r['H'] - rows[j * 10]['H']) for j, r in enumerate(coarse))
    report['coefficient_resolution_difference'] = max(
        abs(r['B_fourier'] - rows[j * 10]['B_fourier']) for j, r in enumerate(coarse))
    report['profile_spatial_truncation_difference'] = max(
        abs(r['H'] - coarse[j]['H']) for j, r in enumerate(shorter))
    report['profile_larger_cutoff_difference'] = max(
        abs(r['H'] - coarse[j]['H']) for j, r in enumerate(larger))
    assert abs(rows[0]['H'] - 1) < 2e-12
    assert abs(rows[-1]['H'] - 1) < 2e-12
    report['profile_table'] = [rows[j] for j in (0, 10, 20, 30, 40)]
    report['B_positive_half'] = B_positive(.5, E)
    report['positive_mellin_shift_error'] = abs(positive_I(1.5, E) - 4 * positive_I(.5, E))
    report['cdf_mass_through_six'] = figures(E, rows)
    with (ROOT / 'fractional_profiles.csv').open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0])); writer.writeheader(); writer.writerows(rows)
    (ROOT / 'spectral_verification.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()

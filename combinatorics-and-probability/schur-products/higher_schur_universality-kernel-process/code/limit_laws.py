#!/usr/bin/env python3
"""Certified enclosures and a figure for the limiting laws in paper.tex.

The enclosure calculations use exact rational arithmetic. Matplotlib is optional:
without it, JSON and CSV are still written. These are evaluations of the proved
limit law, not numerical tests of convergence of random polynomial matrices.
"""
from __future__ import annotations

import argparse
import csv
import json
from decimal import Decimal, localcontext
from fractions import Fraction as F
from pathlib import Path


def decimal(x: F, digits: int = 24) -> str:
    with localcontext() as ctx:
        ctx.prec = digits + 12
        return format(Decimal(x.numerator) / Decimal(x.denominator), f'.{digits}f')


def gamma(q: int, j: int) -> F:
    result = F(1)
    for a in range(1, j + 1):
        result *= 1 - F(1, q**a)
    return result


def gamma_interval(q: int, cutoff: int = 100) -> tuple[F, F]:
    upper = gamma(q, cutoff)
    tail = F(1, (q - 1) * q**cutoff)
    return upper * (1 - tail), upper


def moment_intervals(q: int, cutoff: int = 100):
    mean = sum((F(1, q**j - 1) for j in range(1, cutoff + 1)), F(0))
    variance = sum((F(q**j, (q**j - 1)**2)
                    for j in range(1, cutoff + 1)), F(0))
    t = F(1, (q - 1) * q**cutoff)
    den = 1 - F(1, q**(cutoff + 1))
    return (mean, mean + t / den), (variance, variance + t / den**2)


def monomial_counts(q: int, k: int, degree: int) -> tuple[int, int]:
    coeff = [1] + [0] * degree
    for _ in range(k):
        coeff = [sum(coeff[t-a] for a in range(min(q-1, t)+1))
                 for t in range(degree+1)]
    affine = sum(coeff)
    schur = sum(coeff[t] for t in range(1, degree+1)
                if (degree-t) % (q-1) == 0)
    return affine, schur


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--root', type=Path,
                        default=Path(__file__).resolve().parents[1])
    parser.add_argument('--no-figure', action='store_true')
    args = parser.parse_args()
    out = args.root / 'evidence'
    out.mkdir(parents=True, exist_ok=True)
    results = {'method': 'Exact Fraction enclosures; product and geometric-tail bounds.',
               'cutoff': 100, 'fields': {}, 'dimensions': []}
    csv_rows = []
    for q in (2, 3, 5, 7, 11):
        lo, hi = gamma_interval(q)
        mean, variance = moment_intervals(q)
        item = {'gamma_interval': [decimal(lo), decimal(hi)],
                'gamma_interval_width_upper_bound': decimal(hi-lo, 40),
                'mean_overhead_interval': list(map(decimal, mean)),
                'variance_overhead_interval': list(map(decimal, variance)),
                'maximal_rank_probability': {}, 'overhead_mass': {},
                'critical_nullity_mass': {}}
        for u in range(0, 9):
            den = gamma(q, u)
            item['maximal_rank_probability'][str(u)] = [decimal(lo/den), decimal(hi/den)]
            item['overhead_mass'][str(u)] = [decimal(lo / (q**u * den)),
                                           decimal(hi / (q**u * den))]
            csv_rows.append({'q': q, 'absolute_offset': u,
                             'max_rank_lower': decimal(lo/den),
                             'max_rank_upper': decimal(hi/den)})
        for j in range(5):
            den = q**(j*j) * gamma(q, j)**2
            item['critical_nullity_mass'][str(j)] = [decimal(lo/den), decimal(hi/den)]
        results['fields'][str(q)] = item
    for q in (2, 3, 5):
        for k in (5, 10, 20):
            for d in (2, 3, 4):
                a, s = monomial_counts(q, k, d)
                results['dimensions'].append({'q': q, 'k': k, 'degree': d,
                                              'affine_dimension': a,
                                              'schur_dimension': s})
    (out / 'limit_laws.json').write_text(json.dumps(results, indent=2) + '\n')
    with (out / 'critical_window.csv').open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=csv_rows[0].keys())
        writer.writeheader()
        writer.writerows(csv_rows)
    if not args.no_figure:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 10,
                             'axes.spines.top': False, 'axes.spines.right': False})
        fig, axes = plt.subplots(1, 2, figsize=(10.4, 3.9), constrained_layout=True)
        colors = {2: '#184b73', 3: '#197d7b', 5: '#b06b26'}
        offsets = list(range(-6, 7))
        for q in (2, 3, 5):
            g = float(gamma_interval(q)[0])
            y = [g / float(gamma(q, abs(u))) for u in offsets]
            axes[0].plot(offsets, y, 'o-', color=colors[q], label=f'q = {q}', lw=1.8, ms=4)
        axes[0].set(xlabel='Samples minus polynomial-space dimension',
                    ylabel='Limiting probability of maximal rank', ylim=(0.2, 1.025))
        axes[0].set_xticks(range(-6, 7, 2))
        axes[0].legend(frameon=False)
        axes[0].grid(alpha=.18)
        g2 = float(gamma_interval(2)[0])
        xs = list(range(7))
        probs = [g2 * 2**(-u) / float(gamma(2, u)) for u in xs]
        axes[1].bar(xs, probs, color=colors[2], width=.72)
        axes[1].set(xlabel='Extra samples needed for unique interpolation',
                    ylabel='Limiting probability (binary field)', xticks=xs)
        axes[1].grid(axis='y', alpha=.18)
        mean2 = results['fields']['2']['mean_overhead_interval'][0]
        axes[1].text(.97, .94, f'Mean overhead: {float(mean2):.6f}',
                     transform=axes[1].transAxes, ha='right', va='top', fontsize=10)
        fig.suptitle('Universal laws for every fixed polynomial degree', fontsize=13)
        figure_dir = args.root / 'figures'
        figure_dir.mkdir(parents=True, exist_ok=True)
        fig.savefig(figure_dir / 'critical_window.pdf')
        fig.savefig(figure_dir / 'critical_window.png', dpi=180)
        plt.close(fig)
    print('Wrote certified limiting-law tables and requested figures.')
    for q in (2, 3, 5):
        item = results['fields'][str(q)]
        print(f'q={q}: gamma={item["gamma_interval"][0]}, mean={item["mean_overhead_interval"][0]}')


if __name__ == '__main__':
    main()

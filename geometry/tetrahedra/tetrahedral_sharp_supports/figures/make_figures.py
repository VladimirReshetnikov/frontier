#!/usr/bin/env python3
"""Make publication figures for the tetrahedral enclosure report.

Run: python3 make_figures.py
Dependencies: NumPy, SciPy, Matplotlib.

All plotted roots and coordinates are illustrative floating-point values.
The figures do not participate in proof acceptance. The endpoint labeled
'new finite theorem' requires successful completion of that theorem's full
finite traversal; the separate analytic certificates do not establish it.
"""
from pathlib import Path
from decimal import Decimal, localcontext
from fractions import Fraction
import json

import numpy as np
from scipy.optimize import brentq
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator, FormatStrFormatter, MaxNLocator

ROOT = Path(__file__).resolve().parent
BLUE = '#1B607A'
ORANGE = '#B96B20'
GRAY = '#65737C'
LIGHT = '#D8E0E5'
INK = '#24333D'

PARAMETERS = {
    'theta': Fraction(163723, 100000),
    'beta': Fraction(13, 5),
    'E': Fraction(7, 100),
    'e': Fraction(8537, 125000),
    'd': Fraction(6223293, 100000000),
    'd0': Fraction(6019373, 100000000),
    'A': Fraction(409021, 500000),
    'b': Fraction(549, 500),
    'C': Fraction(94, 125),
    'k': Fraction(6),
}


def upper(theta):
    with localcontext() as ctx:
        ctx.prec = 60
        t = Decimal(theta.numerator) / Decimal(theta.denominator)
        return (Decimal(729) / t) ** (Decimal(1) / Decimal(3))


def style():
    plt.rcParams.update({
        'font.family': 'DejaVu Sans',
        'font.size': 11,
        'axes.labelsize': 11,
        'axes.titlesize': 12,
        'xtick.labelsize': 10,
        'ytick.labelsize': 10.5,
        'legend.fontsize': 9.6,
        'axes.edgecolor': GRAY,
        'axes.labelcolor': INK,
        'text.color': INK,
        'xtick.color': GRAY,
        'ytick.color': INK,
        'axes.linewidth': 0.7,
        'pdf.fonttype': 42,
        'ps.fonttype': 42,
        'savefig.facecolor': 'white',
        'figure.facecolor': 'white',
    })


def save(fig, stem):
    # The same fixed canvas is used for PDF and PNG to preserve layout.
    fig.savefig(ROOT / f'{stem}.pdf', metadata={
        'Title': stem.replace('_', ' ').title(),
        'Subject': 'Tetrahedral enclosure bounds; illustrative figure',
        'Creator': 'make_figures.py (Matplotlib)',
    })
    fig.savefig(ROOT / f'{stem}.png', dpi=220)
    plt.close(fig)


def comparison():
    records = [
        ('Joint tilted variance', Fraction(81791, 50000), GRAY, 'attachment'),
        ('Tilted variance', Fraction(409, 250), GRAY, 'attachment'),
        ('Local envelopes', Fraction(81809, 50000), GRAY, 'strongest attachment'),
        ('New analysis: inherited finite', Fraction(10227, 6250), ORANGE,
         'new analysis with the inherited finite theorem'),
        ('New analysis: new finite', PARAMETERS['theta'], BLUE,
         'new analysis with the new finite theorem'),
    ]
    new = float(upper(PARAMETERS['theta']))
    old = float(upper(Fraction(81809, 50000)))
    fig = plt.figure(figsize=(8.4, 5.9))

    fig.text(0.045, 0.956, '(a)  Global scale', fontweight='bold', fontsize=12)
    ax = fig.add_axes([0.105, 0.735, 0.85, 0.155])
    ax.plot([4.5, 9], [.43, .43], color=LIGHT, lw=12, solid_capstyle='butt')
    ax.plot([4.5, new], [.43, .43], color=BLUE, lw=5, solid_capstyle='butt')
    ax.plot([4.5, 4.5], [.30, .56], color=INK, lw=1.5)
    ax.plot(new, .43, 'o', color=BLUE, ms=6)
    ax.plot(9, .43, 'o', color=GRAY, ms=5)
    ax.text(4.5, .83, 'Lower endpoint\n4.5', ha='left', va='center', fontsize=10)
    ax.text(new, .83, 'New upper endpoint\n7.636117659', ha='center', va='center',
            color=BLUE, fontsize=10)
    ax.text(9, .83, 'Classical bound\n9', ha='right', va='center', color=GRAY,
            fontsize=10)
    ax.set_xlim(4.4, 9.1)
    ax.set_ylim(0, 1.08)
    ax.set_xticks([4.5, 5, 6, 7, 8, 9])
    ax.set_yticks([])
    ax.set_xlabel(r'Universal enclosure-volume ratio $v_*$', labelpad=6)
    for name in ['left', 'right', 'top']:
        ax.spines[name].set_visible(False)

    fig.text(0.045, 0.615, '(b)  Upper endpoints on a magnified scale',
             fontweight='bold', fontsize=12)
    ax = fig.add_axes([0.335, 0.14, 0.62, 0.405])
    xs = [float(upper(t)) for _, t, _, _ in records]
    ys = np.arange(len(records))[::-1]
    ax.axvline(old, color=LIGHT, ls=(0, (3, 3)), lw=1, zorder=0)
    for y, (label, theta, color, scope), x in zip(ys, records, xs):
        ax.plot([7.6360, x], [y, y], color=LIGHT, lw=.8, zorder=1)
        ax.plot(x, y, 'o', color=color, ms=6 if color != GRAY else 5, zorder=3)
        ax.text(x + .000050, y, f'{x:.9f}', color=color, fontsize=9.7,
                ha='left', va='center')
    ax.set_yticks(ys)
    ax.set_yticklabels([x[0] for x in records])
    ax.tick_params(axis='y', length=0, pad=10)
    ax.set_ylim(-.55, 4.55)
    ax.set_xlim(7.6360, 7.63889)
    ax.set_xticks([7.636, 7.637, 7.638])
    ax.xaxis.set_major_formatter(FormatStrFormatter('%.3f'))
    ax.xaxis.set_minor_locator(MultipleLocator(.0005))
    ax.set_xlabel('Upper endpoint (magnified scale)', labelpad=8)
    for name in ['left', 'right', 'top']:
        ax.spines[name].set_visible(False)
    fig.text(.045, .032,
             'The lower endpoint remains 4.5.  Finite-theorem scope is shown for the two new bounds.',
             fontsize=9.5, color=GRAY)
    save(fig, 'bound_comparison')
    return [{'label': label, 'theta': str(t), 'upper_endpoint': str(upper(t)),
             'scope': scope} for label, t, _, scope in records]


def sharp_shifted_product(g):
    beta = float(PARAMETERS['beta'])
    d = float(PARAMETERS['d'])
    m = 1 + g / 3
    t = 1 + beta * m
    D = t ** 3 - beta ** 3
    a = (t ** 3 * m - beta ** 2 * t) / 2
    B = t ** 3 * (m ** 3 - 1)
    if g == 0:
        W = 0.
    else:
        W = brentq(lambda w: a*w - D*w**1.5/(3*np.sqrt(6)) - B,
                   0., 1., xtol=2e-15)
    Q = 3*m*m - W/2
    P = (1 + 3*beta*m + beta*beta*Q) / D
    return P - d*Q + 3*d*d*m - d**3


def upper_coordinate(g):
    beta = float(PARAMETERS['beta'])
    s = 3 + g
    if g == 0:
        return 1.
    def ratio(p):
        y = (s-p)/2
        return (1+beta*s/3)**3*p*y*y/((1+beta*p)*(1+beta*y)**2)
    return brentq(lambda p: ratio(p)-1, s/3+1e-10, s-1e-10, xtol=2e-15)


def envelopes():
    E, e, d, A, b, C, k = [float(PARAMETERS[t])
                           for t in ['E', 'e', 'd', 'A', 'b', 'C', 'k']]
    q = e-d
    fig, axes = plt.subplots(1, 2, figsize=(9.2, 3.65))
    fig.subplots_adjust(left=.085, right=.98, bottom=.21, top=.85, wspace=.32)

    g = np.unique(np.r_[np.linspace(0, E, 650), q])
    exact_lower = np.array([sharp_shifted_product(x) for x in g])
    H = A - b*np.maximum(g-q, 0)
    ax = axes[0]
    ax.plot(g, exact_lower, color=BLUE, lw=2.1,
            label=r'Sharp variance lower bound')
    ax.plot(g, H, color=ORANGE, lw=1.7, ls=(0, (4, 2)),
            label=r'Certified envelope $H(g)$')
    ax.fill_between(g, H, exact_lower, color=BLUE, alpha=.08, linewidth=0)
    ax.axvline(q, color=GRAY, lw=.7, ls=(0, (2, 3)), zorder=0)
    ax.text(q+.001, .751, r'$q=e-d$', rotation=90, va='bottom', ha='left',
            fontsize=9.5, color=GRAY)
    ax.set_xlim(0, E)
    ax.set_ylim(.744, .830)
    ax.xaxis.set_major_locator(MultipleLocator(.02))
    ax.yaxis.set_major_locator(MultipleLocator(.02))
    ax.set_xlabel(r'Row excess $g$')
    ax.set_ylabel('Shifted row product')
    ax.legend(loc='upper right', frameon=False, borderpad=.1, labelspacing=.4,
              fontsize=8.9)
    ax.set_title('(a)  Sharper three-factor envelope', loc='left', pad=13,
                 fontsize=11.2, fontweight='bold')

    delta = np.unique(np.r_[np.linspace(0, d, 650), q])
    ratio = np.array([(A-b*x)/(upper_coordinate(q+x)-d) for x in delta])
    affine = C-k*delta
    ax = axes[1]
    ax.plot(delta, ratio, color=BLUE, lw=2.1,
            label='Bound from local coordinate cap')
    ax.plot(delta, affine, color=ORANGE, lw=1.7, ls=(0, (4, 2)),
            label=r'Affine certificate $C-6\delta$')
    ax.fill_between(delta, affine, ratio, color=BLUE, alpha=.08, linewidth=0)
    ax.set_xlim(0, d)
    ax.set_ylim(.35, .79)
    ax.xaxis.set_major_locator(MultipleLocator(.02))
    ax.yaxis.set_major_locator(MultipleLocator(.1))
    ax.set_xlabel(r'Diagonal deficit $\delta=d-d_i$')
    ax.set_ylabel('Two-factor product lower bound')
    ax.legend(loc='lower left', frameon=False, borderpad=.1, labelspacing=.4,
              fontsize=8.9)
    ax.set_title('(b)  Affine two-factor certificate', loc='left', pad=13,
                 fontsize=11.2, fontweight='bold')

    for ax in axes:
        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)
        ax.grid(axis='y', color=LIGHT, lw=.55, zorder=0)
    fig.text(.085, .035,
             'Illustrative numerical curves. Exact polynomial certificates, rather than sampled values, prove the inequalities.',
             fontsize=9.2, color=GRAY)
    save(fig, 'sharp_envelope')
    return {
        'sampled_minimum_envelope_gap': float(np.min(exact_lower-H)),
        'sampled_minimum_pair_gap': float(np.min(ratio-affine)),
        'note': 'These are illustrative sampled values, not proof acceptance checks.',
    }


def main():
    style()
    comparison_data = comparison()
    envelope_data = envelopes()
    (ROOT / 'figure_data.json').write_text(json.dumps({
        'parameters': {k: str(v) for k, v in PARAMETERS.items()},
        'bound_comparison': comparison_data,
        'illustration_diagnostics': envelope_data,
    }, indent=2) + '\n')
    print(json.dumps({'created': ['bound_comparison.pdf', 'bound_comparison.png',
                                  'sharp_envelope.pdf', 'sharp_envelope.png',
                                  'figure_data.json'],
                      'illustration_diagnostics': envelope_data}, indent=2))


if __name__ == '__main__':
    main()

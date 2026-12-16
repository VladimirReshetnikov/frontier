#!/usr/bin/env python3
"""Render exact limiting laws; these curves are not numerical zeta data."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'figures'
OUT.mkdir(exist_ok=True)
plt.rcParams.update({
    'font.family': 'DejaVu Sans', 'font.size': 10,
    'axes.labelsize': 10, 'axes.titlesize': 11,
    'axes.spines.top': False, 'axes.spines.right': False,
    'pdf.fonttype': 42, 'ps.fonttype': 42,
})
fig, axs = plt.subplots(1, 3, figsize=(10.2, 3.1), layout='constrained')
colors = ['#087F8C', '#7A4BA0', '#DA6A37']
x = np.linspace(0, 5, 600)
axs[0].plot(x, 2 / np.pi * np.arctan(x), lw=2.4, color=colors[0])
axs[0].set(title='Typical selected height', xlabel=r'Height / $R_n$', ylabel='Limiting CDF')
axs[0].axvline(1, color=colors[0], lw=1, alpha=.3, linestyle='--')
x = np.linspace(0, 2, 500)
axs[1].plot(x, 1 - np.exp(-x**3), lw=2.4, color=colors[1])
axs[1].set(title='First omitted height', xlabel=r'Height / $a_n$')
x = np.linspace(.001, 6, 600)
axs[2].plot(x, np.exp(-1/x), lw=2.4, color=colors[2])
axs[2].set(title='Largest selected height', xlabel=r'Height / $b_n$')
for ax in axs:
    ax.set_ylim(0, 1)
    ax.set_xlim(left=0)
    ax.grid(axis='y', color='#E5E9ED', lw=.8)
    ax.set_axisbelow(True)
fig.savefig(OUT / 'limiting_laws.pdf', bbox_inches='tight')
fig.savefig(OUT / 'limiting_laws.png', dpi=180, bbox_inches='tight')
plt.close(fig)
print('Wrote figures/limiting_laws.pdf and figures/limiting_laws.png')

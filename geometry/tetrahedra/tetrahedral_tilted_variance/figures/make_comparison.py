#!/usr/bin/env python3
"""Explanatory plot only; no plot value is used for proof acceptance."""
from pathlib import Path
from decimal import Decimal, localcontext
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FormatStrFormatter

BASE = Path(__file__).resolve().parent
labels = ['Tilted support', 'Shifted contacts', 'Reflected contact hulls', 'This paper']
thresholds = ['1.6307', '1.635056', '1.63506', '1.63582']
with localcontext() as ctx:
    ctx.prec = 50
    values = [float((Decimal(729)/Decimal(t))**(Decimal(1)/3)) for t in thresholds]

plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 10,
                     'axes.labelcolor':'#17394a', 'text.color':'#17394a'})
fig, ax = plt.subplots(figsize=(8.4,3.45))
fig.patch.set_facecolor('white')
positions = [3,2,1,0]
for y, x, label in zip(positions, values, labels):
    color = '#007f78' if label == 'This paper' else '#718797'
    ax.hlines(y, 7.6377, x, color=color, alpha=.35, linewidth=2)
    ax.plot(x, y, 'o', color=color, markersize=7 if label == 'This paper' else 5)
    ax.annotate(f'{x:.12f}', (x,y), xytext=(9,0), textcoords='offset points',
                va='center', fontsize=9, color=color)
ax.set_yticks(positions,labels)
ax.set_xlim(7.6377,7.6502)
ax.set_ylim(-.55,3.5)
ax.set_xticks([7.638,7.640,7.642,7.644,7.646,7.648,7.650])
ax.xaxis.set_major_formatter(FormatStrFormatter('%.3f'))
ax.set_xlabel('Upper bound for the universal enclosure ratio (zoomed axis)',labelpad=9)
ax.grid(axis='x', color='#dce4e8', linewidth=.6)
ax.set_axisbelow(True)
for spine in ['top','right','left']:
    ax.spines[spine].set_visible(False)
ax.spines['bottom'].set_color('#c4d0d7')
ax.tick_params(axis='y',length=0,pad=9)
ax.tick_params(axis='x',color='#c4d0d7')
fig.tight_layout()
fig.savefig(BASE/'bound_comparison.pdf',bbox_inches='tight')
fig.savefig(BASE/'bound_comparison.png',dpi=180,bbox_inches='tight')

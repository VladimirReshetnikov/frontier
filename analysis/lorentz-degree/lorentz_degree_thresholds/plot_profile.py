"""Rebuild the coefficient figure with Python 3, matplotlib and the exact verifier."""
from fractions import Fraction
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
from verify import boundary
from math import exp

color = '#176863'
c = Fraction(858238011794407744, 10**18)
indices = list(range(31))
values = [float(sum(boundary(k, c, c)) / 2) for k in indices]
bulk_floor = 2 - exp(0.5 / float(c))

fig, ax = plt.subplots(figsize=(6.3, 1.14))
fig.subplots_adjust(left=.055, bottom=.21, right=.986, top=.97)
ax.set(xlim=(-.7, 30.6), ylim=(-.18, 4.53), yticks=[0, 2, 4])
ax.xaxis.set_major_locator(MultipleLocator(5))
ax.tick_params(labelsize=7, length=2.6, width=.6, pad=2, colors='#394850')
for side in ('top', 'right'):
    ax.spines[side].set_visible(False)
for side in ('left', 'bottom'):
    ax.spines[side].set_linewidth(.55)
    ax.spines[side].set_color('#748288')
ax.axhline(bulk_floor, color='#869699', linestyle=(0, (3, 3)), linewidth=.8)
ax.scatter(indices, values, color=color, s=13, linewidths=0, zorder=3)
ax.scatter([2], [0], color='#bd582d', s=24, linewidths=0, zorder=4)
ax.annotate('index 2', xy=(2, 0), xytext=(4.8, .96), fontsize=7, color='#934223',
            arrowprops={'arrowstyle': '-', 'lw': .65, 'color': '#934223'})
fig.savefig(Path(__file__).with_name('coefficient_profile.pdf'),
            metadata={'Title': 'Limiting Bernstein coefficients at the critical degree'})

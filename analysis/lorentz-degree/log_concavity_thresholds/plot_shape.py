#!/usr/bin/env python3
"""Generate the shape-threshold figure beside this script; requires matplotlib."""
from math import log, sqrt
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from check_shape import PARAMETER, predicted_offset, shape_threshold
from check import accepts, threshold

plt.rcParams.update({'font.family':'DejaVu Sans', 'mathtext.fontset':'dejavusans',
                     'font.size':8.5, 'pdf.fonttype':42, 'axes.linewidth':0.6,
                     'xtick.major.size':3, 'ytick.major.size':3.0})
q,p = PARAMETER
ms = [*range(1,151), 300]
observed = []
positive = []
for m in ms:
    hint = 2*m + int(predicted_offset(m))
    observed.append(shape_threshold(q,p,m,hint=hint)-2*m)
    if accepts(q,p,m,2*m+2) and not accepts(q,p,m,2*m+1):
        positive.append(2)
    else:
        positive.append(threshold(q,p,m)-2*m)
xs = [300**(i/280) for i in range(281)]
L = log(1+sqrt(2))
curve = [1 + (2*log(x)+7*log(2))/L for x in xs]
fig,ax = plt.subplots(figsize=(6.3,2.65))
fig.subplots_adjust(left=0.092,bottom=0.195,top=0.969,right=0.985)
ax.set_xscale('log')
ax.plot(xs,curve, label=r'Asymptotic boundary $\beta\log m+H$',
        color='#A74720',linewidth=1.6,zorder=2)
ax.scatter(ms,observed,label='Strict log-concavity', marker='o',
           color='#175E78',s=10,linewidths=0,zorder=3)
ax.scatter(ms,positive,label='Nonnegative coefficients', marker='s',
           color='#6D7178',s=8,linewidths=0,zorder=3)
ax.set_xlim(0.90,335)
ax.set_ylim(0,22)
ax.set_xticks([1,2,5,10,20,50,100,300], [1,2,5,10,20,50,100,300])
ax.minorticks_off()
ax.set_yticks([0,5,10,15,20])
ax.grid(axis='y',color='#E6E8EA',lw=0.6,zorder=0)
ax.set_xlabel(r'Power $m$')
ax.set_ylabel(r'Threshold minus $2m$')
handles,labels=ax.get_legend_handles_labels()
ax.legend([handles[i] for i in (1,0,2)], [labels[i] for i in (1,0,2)],
          loc='upper left', frameon=False, fontsize=8,handlelength=1.4)
for side in ['right','top']:
    ax.spines[side].set_visible(False)
for side in ['bottom','left']:
    ax.spines[side].set_color('#80868A')
fig.savefig(Path(__file__).with_name('shape_thresholds.pdf'),
            metadata={'Title': 'Strict log-concavity and positivity thresholds'})

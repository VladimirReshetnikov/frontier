#!/usr/bin/env python3
"""Illustrate exact certificate data; plots never determine acceptance."""
from pathlib import Path
from fractions import Fraction as F
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parents[1]
geometry=json.loads((ROOT/'verification/contact_certificate.json').read_text())
analytic=json.loads((ROOT/'verification/analytic_certificate.json').read_text())
margin={(r['band'],r['kind']):float(F(r['certificate']['vertices']['minimum_margin']))
        for r in analytic['cases']}
series={k:[] for k in ['base','low','high']}
for i,cell in enumerate(geometry['cells']):
    mid=(F(cell['lo'])+F(cell['hi']))/2
    for branch in cell['branches']:
        lower=list(map(F,branch['deficit_lower']))
        series[branch['kind']].append((float(mid),float(lower[0]),float(lower[1]),margin[(i,branch['kind'])]))
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.titlesize':10,
                     'axes.spines.top':False,'axes.spines.right':False,
                     'legend.fontsize':7.5,'pdf.fonttype':42,'ps.fonttype':42})
fig,axes=plt.subplots(1,2,figsize=(7.4,3.15),layout='constrained')
colors={'base':'#6E7780','low':'#236B8E','high':'#BA6531'}
labels={'base':'Unsplit case','low':'Low second depth','high':'High second depth'}
for kind,values in series.items():
    a=np.array(values)
    axes[0].plot(a[:,0],a[:,1],'-o',color=colors[kind],lw=1.25,ms=2.7,
                 label=labels[kind]+r': $\delta_0$')
    axes[1].plot(a[:,0],a[:,3],'-o',color=colors[kind],lw=1.25,ms=2.7,label=labels[kind])
high=np.array(series['high'])
axes[0].plot(high[:,0],high[:,2],'--s',color='#28816B',lw=1.2,ms=2.5,
             label=r'High second depth: $\delta_1$')
axes[0].set_title('Required diagonal deficits')
axes[0].set_ylabel('Lower endpoint of deficit interval')
axes[0].set_ylim(bottom=-.0004)
axes[1].set_title('Minimum exact margin in each box')
axes[1].set_ylabel(r'$16\prod_i U_i-\theta^4$ (log scale)')
axes[1].set_yscale('log')
axes[1].axhline(1/600,color='#7A354B',ls=':',lw=1.1,label=r'Uniform bound $1/600$')
for ax in axes:
    ax.set_xlabel('Largest original depth (band midpoint)')
    ax.set_xlim(.49,1.235)
    ax.grid(axis='y',alpha=.2,lw=.5)
    ax.legend(frameon=True,facecolor='white',framealpha=.96,edgecolor='#dddddd',loc='best')
folder=ROOT/'figures';folder.mkdir(exist_ok=True)
fig.savefig(folder/'two_depth_certificates.pdf',bbox_inches='tight')
fig.savefig(folder/'two_depth_certificates.png',dpi=180,bbox_inches='tight')
plt.close(fig)
print('Generated certificate illustration.')

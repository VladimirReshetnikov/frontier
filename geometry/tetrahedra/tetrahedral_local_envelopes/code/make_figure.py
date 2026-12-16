#!/usr/bin/env python3
"""Illustrate the exact certified envelope; plotting is not proof evidence."""
from pathlib import Path
from fractions import Fraction
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import ScalarFormatter
root=Path(__file__).resolve().parent.parent
r=json.loads((root/'verification/envelope_certificate.json').read_text())
p={k:float(Fraction(v)) for k,v in r['params'].items()}
beta,E,e,d,A,b=[p[k] for k in ['beta','E','e','d','A','b']]
q=e-d
plt.rcParams.update({'font.family':'DejaVu Serif','font.size':10,'axes.titlesize':11,'axes.labelsize':10,'pdf.fonttype':42})
fig,axs=plt.subplots(1,2,figsize=(9.2,3.75),layout='constrained')
blue='#205a71'; amber='#b85d26'
for ax in axs:
 for i,c in enumerate(r['cells']):
  lo,hi,W=[float(Fraction(c[k])) for k in ['lo','hi','W']]
  g=np.linspace(lo,hi,100);s=3+g;D=(1+beta*s/3)**3-beta**3;Q=s*s/3-W*g/2
  f=(1+beta*s+beta*beta*Q)/D-d*Q+d*d*s-d**3
  ax.plot(g,f,color=blue,lw=1.8,label='Certified row lower bound $F_w$' if i==0 else None)
  ax.axvline(hi,color='#cad3d7',lw=.7,zorder=0)
 g=np.linspace(0,E,1400);h=A-b*np.maximum(g-q,0)
 ax.plot(g,h,color=amber,lw=1.6,ls='--',label='Required envelope $H$')
 ax.axvline(q,color='#697c88',lw=.9,ls=':')
 ax.grid(axis='y',color='#e2e7e9',lw=.6)
 ax.set_xlabel('Row excess $g=s-3$')
 ax.spines[['top','right']].set_visible(False)
 ax.yaxis.set_major_formatter(ScalarFormatter(useOffset=False))
axs[0].set_xlim(0,E);axs[0].set_ylim(.744,.83)
axs[0].set_ylabel('Lower bound for $\\prod_j(p_j-d)$')
axs[0].set_title('A. Entire certified interval',loc='left',fontweight='bold')
axs[1].set_xlim(.00535,.00725);axs[1].set_ylim(.8164,.81875)
axs[1].set_xticks([.0055,.0060,.0065,.0070])
axs[1].set_title('B. Detail near $q=e-d$',loc='left',fontweight='bold')
axs[1].annotate('$q=0.0057716$',xy=(q,A),xytext=(.00545,.8166),arrowprops={'arrowstyle':'-','color':'#697c88'},fontsize=9,color='#334952')
handles,labels=axs[0].get_legend_handles_labels()
fig.legend(handles,labels,loc='outside lower center',ncol=2,frameon=False,fontsize=9)
(root/'figures').mkdir(exist_ok=True)
fig.savefig(root/'figures/local_envelope.pdf',bbox_inches='tight')
fig.savefig(root/'figures/local_envelope.png',dpi=190,bbox_inches='tight')
print('Figure generated from the final exact certificate.')

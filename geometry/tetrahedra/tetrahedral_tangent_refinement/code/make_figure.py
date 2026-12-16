#!/usr/bin/env python3
"""Explanatory plot; no plotted decimal authorizes proof acceptance."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]
e=np.linspace(.0665,.0685,500)
q=2*e*e/25;h=e-q
old=2*(1-e)**3
new=2*(1-h*(3+q)**2/3+h*h*(3+q)-h**3)
es=550/8192
qs=2*es*es/25;hs=es-qs
gs=2*(1-hs*(3+qs)**2/3+hs*hs*(3+qs)-hs**3)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False})
fig,ax=plt.subplots(figsize=(7.6,3.7),layout='constrained')
ax.plot(e,old,color='#657A89',lw=2,label=r'Previous $2(1-e)^3$')
ax.plot(e,new,color='#116466',lw=2.4,label=r'Tangent refinement $\Gamma(e)$')
ax.axhline(13/8,color='#BD642B',lw=1.4,ls='--',label=r'Target $\theta=13/8$')
ax.axvline(es,color='#116466',lw=1,ls=':')
ax.scatter([es],[gs],s=30,color='#116466',zorder=4)
ax.annotate(r'$e=550/8192$',(es,gs),xytext=(es+.00048,gs+.0011),arrowprops={'arrowstyle':'-','color':'#116466'},color='#17394A')
ax.set_xlabel('Retained excess depth e')
ax.set_ylabel('Authorized threshold')
ax.grid(alpha=.14)
ax.legend(loc='lower left',frameon=False,fontsize=9)
fig.savefig(ROOT/'figures/depth_gap_comparison.pdf')
fig.savefig(ROOT/'figures/depth_gap_comparison.png',dpi=170)

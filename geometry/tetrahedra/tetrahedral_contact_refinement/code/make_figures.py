#!/usr/bin/env python3
"""Illustrations only; no numerical plot is a proof premise."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
out=Path(__file__).resolve().parents[1]/'figures'
out.mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Serif','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'mathtext.fontset':'stix','savefig.bbox':'tight'})
blue='#216D9A';orange='#BE6C1C';green='#2E7654';gray='#60656B'
theta=31/20

def pair_score(b,c):
    if b*c==0:return 1+max(b,c)
    t=min(1,max(0,(b-c+b*c)/(2*b*c)))
    return (1+t*b)*(1+(1-t)*c)

def cap(b):
    low=0.;high=.55
    if pair_score(b,high)<=theta:return high
    for _ in range(65):
        mid=(low+high)/2
        if pair_score(b,mid)<=theta:low=mid
        else:high=mid
    return low
x=np.linspace(0,.55,801);y=np.array([cap(z) for z in x])
fig,ax=plt.subplots(figsize=(6.4,4.6))
ax.fill_between(x,0,y,color=blue,alpha=.15,label='Full complementary-pair feasible region')
ax.plot(x,y,color=blue,lw=2)
a=22223/50000;b=11983/25000
sx=[0,a,a,b,b,.5,.5,.525,.525,.55];sy=[.55,.55,.525,.525,.5,.5,b,b,a,a]
ax.plot(sx,sy,color=orange,lw=2,label='Five-rectangle outer cover')
ax.set(xlim=(0,.565),ylim=(0,.58),xlabel=r'Excursion $b$',ylabel=r'Complementary excursion $c$')
ax.grid(alpha=.16);ax.legend(frameon=False,loc='lower left',fontsize=8.7)
ax.set_title(r'Excursion cover at $\theta=31/20$',loc='left',pad=13)
fig.savefig(out/'complementary_cover.pdf');fig.savefig(out/'complementary_cover.png',dpi=180);plt.close(fig)
x=np.linspace(0,.08,601)
corner=1.5+2*x-2*x*x
pair=(1.25-x/2)**2
volume=(3.5-2*x*x)**3/27
xs=(13-4*np.sqrt(10))/18;ts=(74+16*np.sqrt(10))/81
fig,ax=plt.subplots(figsize=(6.4,4.6))
ax.plot(x,corner,color=blue,lw=2,label='Corner and whole-arc score')
ax.plot(x,pair,color=orange,lw=2,label='Complementary-pair score')
ax.plot(x,volume,color=green,lw=2,label='Volume-defect score')
ax.axhline(theta,color=gray,ls='--',lw=1,label=r'New target $31/20$')
ax.plot([xs],[ts],marker='o',color=blue,ms=5)
ax.annotate(r'$t_*\approx1.53823$',xy=(xs,ts),xytext=(.031,1.513),arrowprops={'arrowstyle':'-','color':gray},fontsize=10)
ax.set(xlim=(0,.08),ylim=(1.49,1.665),xlabel=r'Latin perturbation $x$',ylabel='Normalized score')
ax.grid(alpha=.16);ax.legend(frameon=False,loc='upper left',fontsize=8.7)
ax.set_title('What the contact relaxation misses',loc='left',pad=13)
fig.savefig(out/'latin_scores.pdf');fig.savefig(out/'latin_scores.png',dpi=180);plt.close(fig)
print('Created both illustrative figures.')

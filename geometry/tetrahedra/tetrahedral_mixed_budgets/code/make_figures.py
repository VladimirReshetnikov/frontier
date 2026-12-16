#!/usr/bin/env python3
"""Optional explanatory figures; not used by any proof acceptance check."""
from pathlib import Path
from fractions import Fraction as F
import json, numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
root=Path(__file__).resolve().parent.parent;out=root/'figures';out.mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
ink='#153e50';teal='#167d8d';orange='#bd5b38';blue='#386cb0'
th=82121/50000;th0=821/500;D0=4235/2048;gamma=12929/6250;k=D0/gamma;h=(1-k)/3
R=1769780208273/500000000000;t=37/40
Bg=(((t*R+(1-t)*(1+gamma))**3/27-1)/t)
axis=k*(Bg+1/3)-1/3
rects=[(.642,.514089),(.514089,.642),(.60245,.562722),(.562722,.60245),(.5629,.5629)]
def cmax(b,theta):
 b=np.array(b)
 out=np.full(b.shape,theta-1)
 mask=b>(theta-1)/theta
 x=b[mask]
 out[mask]=x*(2*theta-1-x+2*np.sqrt(np.maximum(0,theta*(theta-1-x))))/(1+x)**2
 out[b>theta-1]=np.nan
 return out
x=np.linspace(0,.642,4000)
yold=cmax(x,th0)
ynew=np.minimum(axis,np.maximum(0,k*cmax((x+h)/k,th)-h))
ynew[x>axis]=np.nan
fig,axs=plt.subplots(1,2,figsize=(11,4.4),gridspec_kw={'width_ratios':[1,1.1]})
for j,ax in enumerate(axs):
 for a,b in rects:ax.add_patch(Rectangle((0,0),a,b,facecolor='#bce3e8',alpha=.35,edgecolor='none'))
 step_x=[0,.514089,.514089,.562722,.562722,.5629,.5629,.60245,.60245,.642,.642]
 step_y=[.642,.642,.60245,.60245,.5629,.5629,.562722,.562722,.514089,.514089,0]
 ax.plot(step_x,step_y,color=ink,lw=1.4,label='Five-rectangle boundary')
 ax.plot(x,yold,color='gray',lw=1.1,ls='--',label=r'Original $\theta_0$ pair boundary')
 ax.plot(x,ynew,color=teal,lw=1.7,label='Refined transferred constraints')
 ax.scatter([.5629,.60245],[.562722,.514089],color=orange,s=25,zorder=5)
 ax.set_xlabel(r'First contracted excursion $b^{\#}$')
 ax.set_ylabel(r'Complementary excursion $c^{\#}$')
 ax.grid(color='#e7edef',lw=.6)
 if j==0:
  ax.set_xlim(0,.666);ax.set_ylim(0,.666);ax.set_aspect('equal');ax.set_title('Complete finite cap cover',color=ink)
 else:
  ax.set_xlim(.50,.655);ax.set_ylim(.50,.655);ax.set_aspect('equal');ax.set_title('The two gaps excluded by exact tests',color=ink)
  ax.annotate('Inner gap',(.5629,.562722),(.513,.578),arrowprops={'arrowstyle':'-','color':orange},color=orange,fontsize=9)
  ax.annotate('Outer gap',(.60245,.514089),(.606,.541),arrowprops={'arrowstyle':'-','color':orange},color=orange,fontsize=9)
handles,labels=axs[0].get_legend_handles_labels();fig.legend(handles,labels,loc='lower center',ncol=3,frameon=False,fontsize=9)
fig.subplots_adjust(bottom=.20,wspace=.30,top=.90)
fig.savefig(out/'rectangle_transfer.pdf');fig.savefig(out/'rectangle_transfer.png',dpi=170);plt.close(fig)
cfg=json.loads((root/'code'/'parameters.json').read_text());row=cfg['bins'][43]
d=float(F(row['d']));dsp=float(F(row['d0']));C0=float(F(row['pair_lines'][0]['C']));C1=float(F(row['pair_lines'][1]['C']));split=(C1-C0)/3
fig,axs=plt.subplots(1,2,figsize=(10.6,3.7))
for j,ax in enumerate(axs):
 xx=np.linspace(0,d if j==0 else .012,1000)
 l0=C0-6*xx;l1=C1-9*xx
 ax.plot(xx,l0,ls='--',color=blue,lw=1.4,label=r'$C_6-6\delta$')
 ax.plot(xx,l1,ls=':',color=orange,lw=1.6,label=r'$C_9-9\delta$')
 ax.plot(xx,np.maximum(l0,l1),color=teal,lw=2.2,label='Certified active piece')
 ax.axvline(split,lw=.8,color=ink,ls='--')
 ax.set_xlabel(r'Row deficit $\delta$');ax.set_ylabel('Pair-product lower bound')
 ax.grid(color='#e7edef',lw=.6)
 if j==0:ax.set_title('Two active affine pieces',color=ink)
 else:
  ax.set_title('Improved coefficient near zero deficit',color=ink)
  ax.annotate(r'$\sigma=0.00214333\ldots$',xy=(split,C0-6*split),xytext=(.004,.748),arrowprops={'arrowstyle':'-','color':ink},color=ink,fontsize=9)
axs[0].legend(frameon=False,fontsize=9,loc='lower left')
fig.tight_layout();fig.savefig(out/'piecewise_pairs.pdf');fig.savefig(out/'piecewise_pairs.png',dpi=170);plt.close(fig)
print('Two vector figures and previews written.')

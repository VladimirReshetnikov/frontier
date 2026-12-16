#!/usr/bin/env python3
"""Publication figures. These displays are not proof acceptance tests."""
from pathlib import Path
from fractions import Fraction as F
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FormatStrFormatter

HERE = Path(__file__).resolve().parent
plt.rcParams.update({
    'font.family': 'DejaVu Sans', 'font.size': 10,
    'axes.labelsize': 10, 'axes.titlesize': 11,
    'axes.spines.top': False, 'axes.spines.right': False,
    'pdf.fonttype': 42, 'ps.fonttype': 42, 'savefig.dpi': 180,
})
ink, teal, gray = '#163f51', '#167f80', '#6b7681'

d=F('0.06238955'); dL=F('0.06072373'); dS=F('0.05572660')
fig, axes = plt.subplots(1, 2, figsize=(8.8, 3.4), sharey=True)
cases=[('Every original depth is at most 0.9238', [d-dL]*4, teal),
       ('A largest original depth is at least 0.9238', [d-dS,F(0),F(0),F(0)], ink)]
for ax,(title,lo,color) in zip(axes,cases):
    for i,a in enumerate(lo):
        ax.plot([i,i],[float(a),float(d)],color=color,linewidth=12,alpha=.18,solid_capstyle='butt')
        ax.plot([i,i],[float(a),float(d)],color=color,linewidth=1.4)
        ax.scatter(i,float(a),s=40,color=color,zorder=3)
        ax.plot([i-.14,i+.14],[float(d),float(d)],color=color,linewidth=1.4)
    ax.set_title(title,pad=13,fontsize=10)
    ax.set_xticks(range(4),[r'$\delta_0$',r'$\delta_1$',r'$\delta_2$',r'$\delta_3$'])
    ax.set_xlim(-.45,3.45);ax.set_ylim(-.008,.069)
    ax.grid(axis='y',color='#dce1e5',linewidth=.7)
    ax.set_axisbelow(True)
    ax.axhline(float(d),color=gray,ls=':',lw=.8)
axes[0].set_ylabel('Permitted diagonal deficit')
axes[0].text(1.5,-.0056,r'Every lower endpoint: $0.00166582$',ha='center',fontsize=9,color=teal)
axes[1].text(1.5,-.0056,r'First lower endpoint: $0.00666295$',ha='center',fontsize=9,color=ink)
fig.tight_layout(pad=1.6)
fig.savefig(HERE/'depth_dichotomy.pdf',bbox_inches='tight')
fig.savefig(HERE/'depth_dichotomy.png',bbox_inches='tight')
plt.close(fig)

new=(float(F(7231623046875,16257362402)))**(1/3)
values=[float(F(96376078125,216324158))**(1/3),
        float(F(36450000,81859))**(1/3),
        float(F(72900000,163723))**(1/3),new]
labels=['Depth caps','Asymmetric contacts','Sharp supports (best input)','Present bound']
fig,(ax,bx)=plt.subplots(2,1,figsize=(8.8,5.6),gridspec_kw={'height_ratios':[1,2.2]})
ax.plot([4.5,new],[0,0],lw=7,color=teal,alpha=.24)
ax.scatter([4.5,new],[0,0],color=[gray,ink],s=55,zorder=3)
ax.annotate(r'Lower bound: $9/2$',(4.5,0),xytext=(0,15),textcoords='offset points',ha='left',fontsize=10)
ax.annotate('New upper bound: 7.6335853266', (new,0),xytext=(0,15),textcoords='offset points',ha='right',fontsize=10)
ax.set_xlim(4.35,7.85);ax.set_ylim(-.25,.4);ax.set_yticks([])
ax.set_title('Global interval: the lower endpoint remains unchanged',loc='left',pad=12)
ax.set_xlabel(r'Enclosing-volume ratio $v_*$')
ax.spines['left'].set_visible(False)
colors=[gray,gray,teal,ink]
for y,(v,label,color) in enumerate(zip(values,labels,colors)):
    bx.plot([new,v],[y,y],color='#cbd4da',lw=1.5)
    bx.scatter(v,y,color=color,s=49,zorder=3)
    bx.annotate(f'{v:.12f}',(v,y),xytext=(8,0),textcoords='offset points',va='center',fontsize=9,color=color)
bx.set_yticks(range(4),labels);bx.invert_yaxis()
bx.set_xlim(7.6330,7.6395);bx.set_xticks([7.633,7.635,7.637,7.639])
bx.xaxis.set_major_formatter(FormatStrFormatter('%.3f'))
bx.axvline(new,color=ink,linestyle=':',linewidth=.8,alpha=.7)
bx.grid(axis='x',color='#e3e7ea',linewidth=.7);bx.set_axisbelow(True)
bx.set_xlabel('Upper endpoint (magnified scale)')
bx.set_title('Actual final bounds in the supplied reports',loc='left',pad=12)
fig.tight_layout(pad=1.6,h_pad=2.1)
fig.savefig(HERE/'bound_comparison.pdf',bbox_inches='tight')
fig.savefig(HERE/'bound_comparison.png',bbox_inches='tight')
plt.close(fig)
(HERE/'plot_data.json').write_text(json.dumps({'upper_cube':str(F(7231623046875,16257362402)),
    'input_upper_cubes':[str(F(96376078125,216324158)),str(F(36450000,81859)),str(F(72900000,163723))],
    'uniform_diagonal':str(d),'small_deficit':str(d-dL),'large_deficit':str(d-dS),
    'role':'Explanatory plots only. Exact proof is in analytic certificates.'},indent=2)+'\n')
print('Created two PDF figures and PNG previews.')

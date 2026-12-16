#!/usr/bin/env python3
"""Generate exact-geometry explanatory figures; not used in the proof certificate."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
from scipy.spatial import ConvexHull

HERE=Path(__file__).resolve().parent
OUT=HERE/'figures';OUT.mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
fig,axs=plt.subplots(1,2,figsize=(9.2,3.8))
base=np.array([[0.,0.],[1.,0.],[0.,1.]])
chains=[np.array([[-.5,.2],[-.35,-.35],[.3,-.5]]),np.array([[-.5,.8],[0.,0.],[.8,-.5]])]
titles=['Positive endpoint determinant','Negative endpoint determinant']
for ax,chain,title in zip(axs,chains,titles):
    pts=np.concatenate([base,chain]); hull=ConvexHull(pts)
    ax.add_patch(Polygon(pts[hull.vertices],facecolor='#e7eef1',edgecolor='#536b78',linewidth=1.2))
    ax.add_patch(Polygon(base,facecolor='#fff9e7',edgecolor='#c1a85d',linewidth=.9))
    ax.add_patch(Polygon(chain,facecolor='#b9d9df',alpha=.75,edgecolor='none'))
    ax.plot(chain[:,0],chain[:,1],color='#087d8d',linewidth=2.5,zorder=4)
    ax.plot([chain[-1,0],chain[0,0]],[chain[-1,1],chain[0,1]],'--',color='#9a5365',lw=1.2,zorder=3)
    for p,q in zip(chain[:-1],chain[1:]):
        d=q-p
        ax.annotate('',xy=p+.63*d,xytext=p+.42*d,arrowprops={'arrowstyle':'->','color':'#087d8d','lw':1.6})
    ax.scatter(chain[:,0],chain[:,1],s=22,c='#087d8d',zorder=5)
    ax.scatter([0],[0],s=22,c='#17394a',zorder=6)
    ax.annotate('$O$',(0,0),xytext=(5,5),textcoords='offset points')
    ax.annotate('$p$',chain[0],xytext=(-13,4),textcoords='offset points')
    ax.annotate('$q$',chain[-1],xytext=(5,-11),textcoords='offset points')
    ax.text(.28,.29,'Projection\nof $P$',ha='center',color='#816b31',fontsize=9)
    ax.set_title(title,loc='left',fontsize=11,pad=9)
    ax.set_xlabel('$z_i$');ax.set_ylabel('$z_j$',rotation=0,labelpad=10)
    ax.set_xlim(-.66,1.08);ax.set_ylim(-.65,1.09);ax.set_aspect('equal')
    ax.set_xticks([-.5,0,.5,1]);ax.set_yticks([-.5,0,.5,1])
    ax.grid(alpha=.13)
fig.tight_layout(w_pad=2)
fig.savefig(OUT/'projection_chains.pdf',bbox_inches='tight')
fig.savefig(OUT/'projection_chains.png',dpi=180,bbox_inches='tight')
print('Generated projection_chains.pdf and preview.')

from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Circle
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'pdf.fonttype':42})
pos=np.array([[-.6,.5],[.6,.5],[.6,-.5],[-.6,-.5]])
cases=[([1,2,3,0],'No mutual pair',r'$J=\varnothing$'),([1,0,1,2],'One mutual pair',r'$J=\{01\}$'),([1,0,3,2],'Two mutual pairs',r'$J=\{01,23\}$')]
fig,axs=plt.subplots(1,3,figsize=(9.3,3.2))
ink='#16394a';muted='#58717f';accent='#c56b31';blue='#377da3'
for ax,(arcs,title,label) in zip(axs,cases):
 for i,j in enumerate(arcs):
  mutual=arcs[j]==i
  if mutual and i>j:continue
  u,v=pos[i],pos[j];w=(v-u)/np.linalg.norm(v-u);u=u+.15*w;v=v-.15*w
  edge=FancyArrowPatch(u,v,arrowstyle='<->' if mutual else '-|>',mutation_scale=13,lw=2.3 if mutual else 1.5,color=accent if mutual else blue,connectionstyle='arc3,rad=0')
  ax.add_patch(edge)
 for i,p in enumerate(pos):
  ax.add_patch(Circle(p,.125,facecolor='#f3f7f9',edgecolor=ink,lw=1.3,zorder=3))
  ax.text(*p,str(i),ha='center',va='center',color=ink,fontweight='bold',zorder=4)
 ax.set_title(title,color=ink,pad=10,fontweight='bold',fontsize=11)
 ax.text(0,-.85,label,ha='center',va='center',color=muted,fontsize=11)
 ax.set_xlim(-1,1);ax.set_ylim(-1,1);ax.set_aspect('equal');ax.axis('off')
fig.subplots_adjust(left=.03,right=.97,bottom=.07,top=.86,wspace=.05)
base=Path(__file__).resolve().parents[1]/'figures'/'chamber_graphs'
fig.savefig(base.with_suffix('.pdf'),bbox_inches='tight')
fig.savefig(base.with_suffix('.png'),dpi=160,bbox_inches='tight')

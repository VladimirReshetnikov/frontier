#!/usr/bin/env python3
"""Illustrative vector figure. The theorem uses verify.py, not this plot.

Requires NumPy, SciPy, and Matplotlib. Run from the archive directory.
"""
from pathlib import Path
from itertools import product
from fractions import Fraction
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection, Line3DCollection
from scipy.spatial import ConvexHull

plt.rcParams.update({'font.family':'DejaVu Sans', 'font.size':11,
                     'pdf.fonttype':42, 'ps.fonttype':42})
HERE=Path(__file__).resolve().parent
OUT=HERE/'figures'
OUT.mkdir(exist_ok=True)
V=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])
A=np.array([[0,0,0],[422,39,39],[39,422,39],[39,39,422]])
W=np.unique(np.array([-sum(A[j]*V[i] for i,j in enumerate(indices))
                     for indices in product(range(4),repeat=4)]),axis=0)
eta=Fraction(345839,50000)
q=Fraction(91,100)
scale=q*eta/4596
Z=W*float(scale)
base_ratio=Fraction(965762459)*scale**3
hull_ratio=Fraction(5019981,4)*scale**2+279710645*scale**3

def draw_polytope(ax,points,face_color):
    hull=ConvexHull(points)
    from matplotlib.colors import to_rgb
    light=np.array([-.4,-.6,.8]); light/=np.linalg.norm(light)
    shading=.78+.22*np.maximum(0,hull.equations[:,:3]@light)
    colors=np.asarray(to_rgb(face_color))[None,:]*shading[:,None]
    faces=Poly3DCollection(points[hull.simplices],alpha=1,
                           facecolor=colors,edgecolor='none')
    ax.add_collection3d(faces)
    edges={}
    for j,tri in enumerate(hull.simplices):
        for k in range(3):
            pair=tuple(sorted((tri[k],tri[(k+1)%3])))
            edges.setdefault(pair,[]).append(j)
    segments=[]
    elev,azim=np.deg2rad([19,-58])
    camera=np.array([np.cos(elev)*np.cos(azim),np.cos(elev)*np.sin(azim),np.sin(elev)])
    for (p1,p2),adjacent in edges.items():
        if not any(hull.equations[j,:3]@camera>0 for j in adjacent):
            continue
        if len(adjacent)!=2 or np.linalg.norm(hull.equations[adjacent[0],:3]
                                              -hull.equations[adjacent[1],:3])>1e-7:
            segments.append(points[[p1,p2]])
    ax.add_collection3d(Line3DCollection(segments,colors='#244454',linewidths=.55,alpha=.9))
    ax.set(xlim=(-1.35,1.35),ylim=(-1.35,1.35),zlim=(-1.35,1.35))
    ax.set_box_aspect((1,1,1))
    ax.set_proj_type('ortho')
    ax.view_init(elev=19,azim=-58)
    ax.set_axis_off()

fig=plt.figure(figsize=(11.4,4.8),facecolor='white')
ax1=fig.add_subplot(121,projection='3d')
ax2=fig.add_subplot(122,projection='3d')
draw_polytope(ax1,Z,'#8FC7CB')
draw_polytope(ax2,np.vstack([Z,V]),'#9ECCD0')
ax2.scatter(*V.T,s=37,color='#BA6B1E',depthshade=False,zorder=10)
ax1.set_title('(a) Contracted average $zW$',fontsize=14,color='#17394A',pad=1)
ax2.set_title('(b) Hull with the four contacts of $P$',fontsize=14,color='#17394A',pad=1)
fig.text(.265,.075,rf'$|zW|/|P|={float(base_ratio):.6f}$',ha='center',color='#17394A',fontsize=13)
fig.text(.755,.075,rf'$|\mathrm{{conv}}(P,zW)|/|P|={float(hull_ratio):.6f}>3.06945$',
         ha='center',color='#17394A',fontsize=13)
fig.subplots_adjust(left=.01,right=.99,top=.91,bottom=.1,wspace=.02)
fig.savefig(OUT/'averaged_body.pdf',bbox_inches='tight',pad_inches=.08)
fig.savefig(OUT/'averaged_body.png',dpi=180,bbox_inches='tight',pad_inches=.08)
print('W vertices and hull generated for illustration only.')
print('Exact normalized base volume:',base_ratio)
print('Exact normalized hull volume:',hull_ratio)

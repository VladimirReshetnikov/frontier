"""Scientific schematic for the motionless-fit construction.

The drawing is explanatory, not a numerical proof. The exact chamber uses
infinitely many gaps; the finite Cantor stages shown here still contain intervals.
"""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

OUT = Path(__file__).resolve().parent
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10,
                     "axes.titlesize": 13, "pdf.fonttype": 42})
fig = plt.figure(figsize=(11.8, 6.0), facecolor="white")
ax = fig.add_subplot(121, projection="3d", computed_zorder=False)
a = 0.35  # exaggeration for visibility; the theorem allows a as small as desired
th, ph = np.meshgrid(np.linspace(0, 2*np.pi, 150), np.linspace(0, np.pi, 80))
u = np.array([np.sin(ph)*np.cos(th), np.sin(ph)*np.sin(th), np.cos(ph)])
s4 = (u**4).sum(axis=0)
x = (1-a/2-1.5*a*s4)*u + 2*a*u**3
ax.plot_surface(*x, color="#39a3a0", alpha=0.9, linewidth=0,
                antialiased=True, shade=True, rstride=2, cstride=2, zorder=1)
tips = np.vstack([np.eye(3), -np.eye(3)])
ax.scatter(*tips.T, color="#ce654a", s=35, depthshade=False, zorder=10)
for i in range(3):
    q = np.zeros((2, 3)); q[0,i]=-1.13; q[1,i]=1.13
    ax.plot(*q.T, color="#697887", alpha=.45, linewidth=.8)
ax.view_init(elev=22, azim=32)
ax.set_box_aspect([1,1,1]); ax.set_axis_off()
ax.set_xlim(-1.15,1.15); ax.set_ylim(-1.15,1.15); ax.set_zlim(-1.15,1.15)
ax.set_title("One fixed smooth inner solid", pad=3, fontweight="bold", color="#172f44")
ax.text2D(.08, -.035, "Six tips touch the unit sphere.\nThe deviation from a sphere is exaggerated.",
          transform=ax.transAxes, color="#40576b", fontsize=10)

bx = fig.add_subplot(122)
bx.set_title("Many permitted values, no interval", loc="left", fontweight="bold", color="#172f44")
eta=.28
intervals=[(0.,1.)]
for n in range(6):
    if n:
        gap=eta*2**(1-2*n)
        new=[]
        for left,right in intervals:
            mid=(left+right)/2
            new.extend([(left,mid-gap/2),(mid+gap/2,right)])
        intervals=new
    y=5-n
    for left,right in intervals:
        bx.add_patch(Rectangle((left,y-.16),right-left,.32,facecolor="#168d8d",edgecolor="none"))
    bx.text(-.04,y,f"Stage {n}",ha="right",va="center",fontsize=10,color="#40576b")
bx.text(0,-.65,"Continue indefinitely",fontsize=11,fontweight="bold",color="#172f44")
bx.text(0,-1.45,"The limiting set retains 72% of this interval,\nbut contains no interval of positive length.",
        fontsize=10,color="#40576b",linespacing=1.6)
bx.text(0,-2.35,"For the theorem, retain as close to 100% as desired.\nA fitting rotation has all nine matrix entries in this set.",
        fontsize=9.5,color="#40576b",linespacing=1.6)
bx.set_xlim(-.22,1.03); bx.set_ylim(-2.75,5.7); bx.axis("off")
fig.subplots_adjust(left=.01,right=.98,top=.88,bottom=.12,wspace=.04)
fig.text(.025,.025,"Schematic only: a finite drawing cannot show the infinitely many gaps responsible for the absence of motion.",
         fontsize=9,color="#667788")
fig.savefig(OUT/"construction_schematic.pdf",bbox_inches="tight")
fig.savefig(OUT/"construction_schematic.png",dpi=190,bbox_inches="tight")
print("Wrote construction_schematic.pdf and construction_schematic.png")

"""Rebuild the illustrative plots in the paper (Python, NumPy, Matplotlib)."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

out = Path(__file__).resolve().parent
plt.rcParams.update({"font.family":"DejaVu Sans", "font.size":9, "axes.spines.top":False,
                     "axes.spines.right":False, "axes.labelcolor":"#25323e",
                     "xtick.color":"#415263", "ytick.color":"#415263"})
T = 0.2918514510552006
slope = 1/(4*T)
t = np.linspace(0,1.6,751)
n = np.arange(1,61)[:,None]
chi = np.array([0 if k%53==0 else 1 if pow(int(k),26,53)==1 else -1
                for k in n[:,0]])[:,None]
K = 2*np.exp(t/2)*(chi*np.exp(-np.pi*n*n*np.exp(2*t)/53)).sum(axis=0)
a = np.linspace(0,4,901)
s = np.maximum(4*a*T,1)
F = (np.sqrt(s*s-1)-np.arccos(1/s))/np.pi
fig, ax = plt.subplots(1,2,figsize=(7.0,2.65),layout="constrained")
ax[0].axhline(0,color="#71808b",lw=.7)
ax[0].fill_between(t,K,0,where=t<=T,color="#e5c1bb")
ax[0].plot(t,K,color="#234966",lw=2)
ax[0].plot(T,0,"o",color="#9d493c",ms=4)
ax[0].annotate(r"$T_{53}$",(T,0),xytext=(T+.1,-.15),fontsize=9)
ax[0].set(xlabel="Logarithmic theta variable  $t$",ylabel=r"$K_{53}(t)$",xlim=(0,1.6))
ax[1].plot(a,F,color="#234966",lw=2)
ax[1].axvline(slope,color="#9d493c",lw=1,ls="--")
ax[1].text(slope+.09,.88,r"$\alpha_{53}=0.85660\ldots$",fontsize=8,color="#913e32")
ax[1].set(xlabel=r"Matrix growth coefficient  $\alpha$",ylabel=r"Limiting negative count  $n_-/m$",xlim=(0,4),ylim=(-.045,1.1))
fig.savefig(out/"conductor_53.pdf",metadata={"Title":"Theta kernel and limiting negative eigenvalue count at conductor 53"})

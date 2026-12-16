#!/usr/bin/env python3
"""Optional scientific illustration; not part of the exact certificate."""
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parent.parent
h=json.loads((ROOT/'data/rectangular_hull.json').read_text())
ts=[i/500 for i in range(501)]
exact=[2+(max(0,2*t-1)**2/(4*t) if t else 0) for t in ts]
old=[max(2,1.75+.5*t) for t in ts]
new=[max(sum(v*x for v,x in zip(c,[1,1,t])) for c in h['supports'])/h['scale']+(2+t)/h['scale'] for t in ts]
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10})
fig,ax=plt.subplots(figsize=(6.4,3.5),layout='constrained')
ax.plot(ts,old,color='#9b5d13',ls='--',lw=1.8,label='Prior affine envelope')
ax.plot(ts,new,color='#196e8c',lw=2,label='Certified grid-20 envelope')
ax.plot(ts,exact,color='#242424',lw=1.2,label='Imported rectangular upper curve')
ax.set(xlabel='Inner-dimension exponent t in (1, 1, t)',ylabel='Arithmetic exponent',xlim=(0,1),ylim=(1.98,2.27))
ax.grid(alpha=.2);ax.legend(loc='upper left',frameon=False)
(ROOT/'figures').mkdir(exist_ok=True)
fig.savefig(ROOT/'figures/rectangular_backend.pdf')
fig.savefig(ROOT/'figures/rectangular_backend.png',dpi=180)
print('Wrote rectangular backend figure.')

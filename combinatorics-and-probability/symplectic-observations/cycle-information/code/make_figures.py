#!/usr/bin/env python3
"""Produce exact-formula research figures (no simulated data)."""
from pathlib import Path
import csv
import math
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
FIG = ROOT / 'figures'
FIG.mkdir(exist_ok=True)

def full_information(s):
    return ((2**s-1)*(2**s-2)//6
            - s*(2**(s-1)-1) + s*(s-1)//2)

def cycle_information(s):
    return (2**(s-1)-1)*(2**(s-1)-2)//6

plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,
                    'axes.spines.top':False,'axes.spines.right':False,
                    'pdf.fonttype':42,'ps.fonttype':42})
fig, ax = plt.subplots(1,2,figsize=(10.4,3.6),layout='constrained')
s = np.arange(3,33)
coord = (s-2)/s
info = np.array([cycle_information(int(k))/full_information(int(k)) for k in s])
ax[0].plot(s,coord,color='#167c80',lw=2.4,label='Independent coordinates retained')
ax[0].plot(s,info,color='#a9443d',lw=2.4,label='Detection information retained')
ax[0].axhline(.25,color='#a9443d',lw=.9,ls='--',alpha=.6)
ax[0].set(xlabel='Vertices in each clique',ylabel='Fraction retained',
          ylim=(0,1.02),xlim=(3,32),title='All cycle parities')
ax[0].legend(loc='best',fontsize=8.2,frameon=False)
ax[0].grid(axis='y',alpha=.16)

tau = np.linspace(0,24,241)
phi = lambda x: (1+math.erf(x/math.sqrt(2)))/2
full = [2*phi(math.sqrt(t)/2)-1 for t in tau]
cyc = [2*phi(math.sqrt(t)/4)-1 for t in tau]
ax[1].plot(tau,full,color='#167c80',lw=2.4,label='All pairings')
ax[1].plot(tau,cyc,color='#a9443d',lw=2.4,label='All cycle parities')
ax[1].set(xlabel=r'Full-data information $\tau$',ylabel='Optimal total variation',
          ylim=(0,1.02),xlim=(0,24),title='Limit for growing cliques')
ax[1].legend(loc='lower right',fontsize=8.5,frameon=False)
ax[1].grid(axis='y',alpha=.16)
fig.savefig(FIG/'cycle_information.pdf')
fig.savefig(FIG/'cycle_information.png',dpi=170)
plt.close(fig)

with (FIG/'cycle_information_data.csv').open('w',newline='') as f:
    w=csv.writer(f)
    w.writerow(['vertices','pairing_coordinates','cycle_coordinates',
                'full_information_coefficient','cycle_information_coefficient',
                'coordinate_fraction','information_fraction'])
    for k in s:
        k=int(k);r=full_information(k);c=cycle_information(k)
        w.writerow([k,k*(k-1)//2,(k-1)*(k-2)//2,r,c,(k-2)/k,c/r])

print('Wrote cycle_information.pdf, cycle_information.png and exact-formula CSV.')

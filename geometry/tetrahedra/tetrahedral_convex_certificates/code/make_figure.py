#!/usr/bin/env python3
"""Illustrate the certified sharp envelope and all sixteen vertex margins.

The floating-point variance inversion is used only for the figure. The proof
uses the separately stored exact polynomial and rational vertex certificates.
"""
from pathlib import Path
from fractions import Fraction as F
import json,math
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parent.parent


def sharp_lower(g,beta,d):
    m=1+g/3
    power=(1+beta*m)**3
    D=power-beta**3
    a=(power*m-beta*beta*(1+beta*m))/2
    B=power*(m**3-1)
    if g==0:W=0.
    else:
        lo,hi=0.,1.
        for _ in range(80):
            W=(lo+hi)/2
            value=a*W-D*W**1.5/(3*math.sqrt(6))
            if value<B:lo=W
            else:hi=W
        W=(lo+hi)/2
    sigma=(3+g)**2/3-W/2
    return (1+beta*(3+g)+beta*beta*sigma)/D-d*sigma+d*d*(3+g)-d**3


def main():
    parameters=json.loads((ROOT/'verification/final_parameters.json').read_text())
    p={k:F(v) for k,v in parameters['analytic'].items()}
    beta,E,e,d,A,b,theta=(p[k] for k in ['beta','E','e','d','A','b','theta'])
    q=e-d
    cert=json.loads((ROOT/'verification/sharp_certificate.json').read_text())
    grid=sorted(set([float(E)*j/600 for j in range(601)]+[float(q)]))
    H=[float(A)-float(b)*max(g-float(q),0) for g in grid]
    lower=[sharp_lower(g,float(beta),float(d)) for g in grid]
    ratios=[F(v['margin'])/theta**4 for v in cert['vertices']['vertices']]
    labels=[f'{i:04b}' for i in range(16)]
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,
                        'axes.labelsize':9,'axes.titlesize':10,
                        'pdf.fonttype':42,'ps.fonttype':42})
    ink='#173E50';blue='#237A95';gold='#D68A39';pale='#DCEFF2'
    fig,axes=plt.subplots(1,2,figsize=(9.5,3.5),gridspec_kw={'width_ratios':[1.06,1]})
    ax=axes[0]
    ax.axvspan(0,float(q),color=pale,alpha=.9,zorder=0)
    ax.axvspan(float(q),float(E),color='#F4F7F8',zorder=0)
    ax.fill_between(grid,H,lower,color=blue,alpha=.16)
    ax.plot(grid,lower,color=blue,lw=1.7,label='Sharp variance estimate')
    ax.plot(grid,H,color=ink,lw=1.4,ls='--',label=r'Certified envelope $H(g)$')
    ax.axvline(float(q),color='#6C8793',ls=':',lw=1)
    ax.set_xlim(0,float(E))
    ax.set_xlabel(r'Row excess $g$')
    ax.set_ylabel('Shifted product lower bound')
    ax.set_title('Two certified intervals',loc='left',fontweight='bold',color=ink)
    ax.legend(loc='upper right',frameon=False,fontsize=8)
    ax.text(float(q)+.001, min(H)+.006,r'$q$',color=ink,fontsize=10)
    ax.grid(axis='y',alpha=.18)
    ax=axes[1]
    minimum=min(range(16),key=lambda i:ratios[i])
    colors=[gold if i==minimum else blue for i in range(16)]
    ax.bar(range(16),list(map(float,ratios)),color=colors,width=.77,zorder=3)
    ax.set_yscale('log')
    ax.set_ylim(min(map(float,ratios))*.55,max(map(float,ratios))*1.55)
    ax.set_xticks(range(16),labels,rotation=70,ha='right',fontsize=7.4)
    ax.set_xlabel('Vertex (bits select the upper endpoints)')
    ax.set_ylabel(r'$16\prod_i U_i/\theta^4-1$')
    ax.set_title('All 16 vertex tests pass',loc='left',fontweight='bold',color=ink)
    ax.grid(axis='y',which='major',alpha=.2,zorder=0)
    ax.text(minimum+.25,float(ratios[minimum])*1.25,'minimum',color=gold,fontsize=7.5)
    for ax in axes:
        ax.spines['top'].set_visible(False);ax.spines['right'].set_visible(False)
        ax.spines['bottom'].set_color('#B0BEC5');ax.spines['left'].set_color('#B0BEC5')
        ax.tick_params(colors='#455A64')
    fig.tight_layout(w_pad=2.2)
    out=ROOT/'figures';out.mkdir(exist_ok=True)
    fig.savefig(out/'certified_envelope.pdf',bbox_inches='tight')
    fig.savefig(out/'certified_envelope.png',dpi=180,bbox_inches='tight')
    data={'scope':'Illustrative floating-point curves only; vertex ratios are converted from exact certificate fractions.',
          'g':grid,'certified_H':H,'sharp_variance_estimate':lower,
          'vertex_labels':labels,'normalized_vertex_margins':list(map(str,ratios))}
    (ROOT/'verification/figure_data.json').write_text(json.dumps(data,indent=2)+'\n')
    print('Wrote figures/certified_envelope.pdf and figures/certified_envelope.png')


if __name__=='__main__':main()

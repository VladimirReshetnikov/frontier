#!/usr/bin/env python3
"""Reproducible numerical illustrations, distinct from exact verification.

No numerical experiment establishes an asymptotic theorem. All simulations use
the stated random-query model and a fixed, recorded pseudorandom seed.
"""
from pathlib import Path
import argparse, json, math, random, statistics
import mpmath as mp
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
EVIDENCE = ROOT / 'evidence'
FIGURES = ROOT / 'figures'
SEED = 20261128

def parameters(q, p=None):
    mp.mp.dps = 70
    q = mp.mpf(q)
    p = (1-1/q)*(1-1/q**2) if p is None else mp.mpf(p)
    entropy = (p*mp.log(q-1)-p*mp.log(p)-(1-p)*mp.log(1-p))/mp.log(q)
    R = 1-entropy
    h = mp.log((q-1)*(1-p)/p)/mp.log(q)
    h2 = -1/(mp.log(q)*p*(1-p))
    a = 2*mp.sqrt(p*(1-p)*mp.log(q))
    beta = mp.mpf(2)/3*(2*p-1)*mp.log(q)
    lam = a*mp.sqrt(2*R)*h
    mu = a*a*h*h+4*R+2*R*h*beta
    return dict(q=q,p=p,R=R,h=h,h2=h2,a=a,beta=beta,lam=lam,mu=mu)

def rank2_minimum(n, length, rng):
    # Each integer is the full query record of one linear functional.
    xb = [rng.getrandbits(length) for _ in range(n)]
    yb = [rng.getrandbits(length) for _ in range(n)]
    xs, ys = [0]*(1<<n), [0]*(1<<n)
    for u in range(1,1<<n):
        bit = u & -u
        j = bit.bit_length()-1
        xs[u] = xs[u ^ bit] ^ xb[j]
        ys[u] = ys[u ^ bit] ^ yb[j]
    minimum, planes = length, 0
    for u in range(1,1<<n):
        for v in range(u+1,1<<n):
            if v < (u ^ v):  # u<v<u+v: one basis per binary two-plane.
                weight = ((xs[u] & ys[v]) ^ (xs[v] & ys[u])).bit_count()
                minimum = min(minimum, weight)
                planes += 1
    expected = ((1<<n)-1)*((1<<n)-2)//6
    assert planes == expected
    return minimum

def simulations(quick=False):
    rng = random.Random(SEED)
    settings = [(4,100),(5,80),(6,60),(7,40),(8,25),(9,15),(10,8)]
    if quick:
        settings = [(4,12),(5,10),(6,8),(7,6)]
    p = 3/8
    a = float(parameters(2)['a'])
    result=[]
    for n,repeats in settings:
        length = round((n*(n-1)//2)/0.025)
        values = [rank2_minimum(n,length,rng) for _ in range(repeats)]
        normalized = [(p*length-v)/math.sqrt(n*length) for v in values]
        result.append(dict(n=n,N=length,repetitions=repeats,
            rank_two_projective_forms=((1<<n)-1)*((1<<n)-2)//6,
            minimum_weights=values,normalized_mean=statistics.mean(normalized),
            normalized_std=statistics.stdev(normalized),asymptotic_constant=a))
        print(json.dumps({k:v for k,v in result[-1].items() if k!='minimum_weights'}),flush=True)
    return dict(method='Monte Carlo, exhaustive rank-two search in each sampled design',
                seed=SEED, scope='rank-two minimum only; higher ranks are not searched',results=result)

def figures(params, sim=None):
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,
        'axes.spines.right':False,'figure.dpi':130,'savefig.bbox':'tight'})
    fig,axes=plt.subplots(1,2,figsize=(10.5,3.7))
    for ax,par,title in zip(axes,[params[0],parameters(2,'0.25')],
            ['Alternating pairings over the binary field','Binary quadratic evaluations']):
        a=float(par['a']); lam=float(par['lam'])
        x=np.linspace(-lam*.35,lam*2.2,500)
        line=a*x/lam
        ax.plot(x,np.maximum(a,line),color='#136f75',lw=2.8,label='Proved limiting deficit')
        ax.plot(x,line,color='#c58038',lw=1.4,ls='--',label='Dense-message branch')
        ax.axvline(lam,color='#687585',lw=1,ls=':')
        ax.text(lam,.06*a,f'  shift = {lam:.6f}',fontsize=9)
        ax.set_ylim(0,2.3*a);ax.set_xlim(x[0],x[-1]);ax.set_title(title,fontsize=11)
        ax.set_xlabel(r'Rate offset $\lambda=\sqrt{n}(R_n-R_c)$')
        ax.set_ylabel(r'Limit of $(pN-d_n)/\sqrt{nN}$')
        ax.legend(frameon=False,fontsize=8,loc='upper left')
    fig.tight_layout()
    fig.savefig(FIGURES/'crossover.pdf');fig.savefig(FIGURES/'crossover.png');plt.close(fig)
    if sim:
        rows=sim['results'];fig,ax=plt.subplots(figsize=(6.8,3.6))
        x=[r['n'] for r in rows]; y=[r['normalized_mean'] for r in rows]
        err=[r['normalized_std'] for r in rows]
        ax.errorbar(x,y,yerr=err,fmt='o-',capsize=4,color='#136f75',label='Mean with one sample standard deviation')
        a=float(params[0]['a']);ax.axhline(a,color='#c58038',ls='--',label=f'Asymptotic constant {a:.6f}')
        ax.set_xlabel('Underlying vector dimension n');ax.set_ylabel(r'$(3N/8-d_n^{(2)})/\sqrt{nN}$')
        ax.set_title('Small dimensions: convergence is slow',loc='left');ax.legend(frameon=False,fontsize=8)
        fig.tight_layout();fig.savefig(FIGURES/'simulation.pdf');fig.savefig(FIGURES/'simulation.png');plt.close(fig)

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--quick',action='store_true');parser.add_argument('--skip-simulation',action='store_true');args=parser.parse_args()
    EVIDENCE.mkdir(parents=True,exist_ok=True);FIGURES.mkdir(parents=True,exist_ok=True)
    params=[parameters(q) for q in [2,3,4,5,8,16]]
    serial=[{k:mp.nstr(v,55) for k,v in row.items()} for row in params]
    (EVIDENCE/'constants.json').write_text(json.dumps({'precision_decimal_digits':70,'alternating':serial,
        'boolean_quadratic':{k:mp.nstr(v,55) for k,v in parameters(2,'0.25').items() if k in {'q','p','R','h','a','lam'}}},indent=2)+'\n')
    sim=None if args.skip_simulation else simulations(args.quick)
    if sim:(EVIDENCE/'simulation.json').write_text(json.dumps(sim,indent=2)+'\n')
    figures(params,sim)

if __name__=='__main__':main()

#!/usr/bin/env python3
"""Reproduce algebra checks and finite-product illustrations.

These experiments concern exact finite tilted product laws. They do not sample
the rare event X <= x and are not numerical proofs of the asymptotic theorem.
"""
from pathlib import Path
import csv
import json
import math
import platform
import numpy as np
import scipy
from scipy.special import erfcx, ndtr
from scipy.integrate import quad
import sympy as sp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'data'
FIG = ROOT / 'figures'
DATA.mkdir(exist_ok=True)
FIG.mkdir(exist_ok=True)
SEED = 20261129

def profile(tau):
    return 2.0 * ndtr(np.asarray(tau) / 2.0) - 1.0

def log_m(eps, r):
    eps = np.asarray(eps, dtype=float)
    if r == 1:
        return -np.log1p(eps)
    if r != 2:
        raise ValueError('This verification uses r=1 and r=2.')
    ans = np.empty_like(eps)
    small = eps < 1e-5
    z = eps[small]
    coeff = [0.0] + [(-1.0)**i * math.factorial(2*i) / math.factorial(i)
                     for i in range(1, 7)]
    ans[small] = np.log1p(np.polynomial.polynomial.polyval(z, coeff))
    z = eps[~small]
    ans[~small] = (0.5*np.log(np.pi)-np.log(2)-0.5*np.log(z)
                   + np.log(erfcx(1/(2*np.sqrt(z)))))
    return ans

def estimate_tv(eps, r, corrected, samples, rng):
    # Shape theta=1. Under the reference, U_j are independent Exp(1).
    c = 1.0 if r == 1 else 4.0
    rates = 1+c*eps if corrected else np.ones_like(eps)
    const = -np.log(rates).sum() - log_m(eps, r).sum()
    values = []
    for start in range(0, samples, 128):
        count = min(128, samples-start)
        z = rng.exponential(size=(count, len(eps))) / rates
        ell = -(z**r) @ eps + z @ (rates-1) + const
        values.append(-np.expm1(np.minimum(ell, 0)))
    values = np.concatenate(values)
    return float(values.mean()), float(values.std(ddof=1)/np.sqrt(samples))

def main():
    theta = sp.symbols('theta', positive=True)
    exact = []
    for r in [1, 2, 3]:
        mu = sp.rf(theta, r)
        variance = sp.expand(sp.rf(theta, 2*r)-mu**2)
        covariance = r*mu
        residual = sp.factor(variance-covariance**2/theta)
        exact.append({'r':r, 'mean':str(mu), 'variance':str(sp.factor(variance)),
                      'covariance':str(covariance), 'residual':str(residual)})
    assert sp.simplify(sp.rf(theta,2)-theta**2-theta)==0
    r2res = sp.rf(theta,4)-sp.rf(theta,2)**2-(2*sp.rf(theta,2))**2/theta
    assert sp.simplify(r2res-2*theta*(theta+1))==0
    assert sp.Rational(5**3,4**4) == sp.Rational(125,256)
    d, c, s, kap, b, v = sp.symbols('d c s kap b v', positive=True)
    c_of_k = kap*(s+1)/s*d**(-1/(s+1))
    height_const = b*b*v*d*s/(s+1)**2*c_of_k**(s+1)
    count_const = b*b*v*(s+1)**(s-1)/s**s*kap**(s+1)
    # Exact substitutions with rational s avoid branch simplification ambiguity.
    for ss in [sp.Rational(1,2),1,2,4,8,12]:
        assert sp.simplify((height_const/count_const).subs(s,ss)) == 1
    quadrature = []
    for eps in [1e-8,1e-5,1e-3,0.02,0.2,1.0]:
        m, err = quad(lambda z: math.exp(-z-eps*z*z),0,np.inf,
                      epsabs=2e-13,epsrel=2e-13)
        calc = float(np.exp(log_m(np.array([eps]),2)[0]))
        assert abs(calc-m)<2e-12
        quadrature.append({'epsilon':eps,'closed_form':calc,'quadrature':m,
                           'absolute_difference':abs(calc-m)})

    rng = np.random.default_rng(SEED)
    rows = []
    samples = 6000
    for r in [1,2]:
        variance, residual = ((1.0,0.0) if r==1 else (20.0,4.0))
        for tau in [0.5,1.5,3.0]:
            for k in [64,256,1024,4096]:
                w = (np.arange(1,k+1,dtype=float)/k)**(2*r)
                eps = tau/np.sqrt(variance)*w/np.linalg.norm(w)
                for corrected in [False,True]:
                    tv, se = estimate_tv(eps,r,corrected,samples,rng)
                    prediction = float(profile(tau*np.sqrt(residual/variance)
                                               if corrected else tau))
                    if r==1 and corrected:
                        assert tv < 1e-10
                    rows.append({'r':r,'k':k,'tau_unit':tau,'corrected':corrected,
                                 'epsilon_max':float(eps.max()),
                                 'energy':float(eps@eps),'mc_samples':samples,
                                 'tv_estimate':tv,'standard_error':se,
                                 'limiting_profile':prediction})
    with (DATA/'finite_product_profiles.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)

    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,
                         'axes.spines.top':False,'axes.spines.right':False,
                         'axes.labelcolor':'#172636','text.color':'#172636',
                         'axes.titleweight':'semibold'})
    rr=np.linspace(0.03,4,500)
    fig,ax=plt.subplots(figsize=(7.1,3.65),layout='constrained')
    ax.plot(rr,4*rr/(4*rr+1),color='#006d77',lw=2.5)
    for r,label in [(0.25,'1/2'),(0.5,'2/3'),(1,'4/5'),(2,'8/9'),(3,'12/13')]:
        be=4*r/(4*r+1);ax.scatter([r],[be],s=28,color='#db6c27',zorder=3)
        ax.annotate(label,(r,be),xytext=(5,-17 if r>=1 else 6),
                    textcoords='offset points',fontsize=10)
    ax.set(xlabel=r'Shape exponent $r$ in $e^{-b g^r}$',ylabel=r'Critical count exponent $\beta$',
           xlim=(0,4),ylim=(0,1.02),title=r'Gamma approximation thresholds: $k$ of order $n^\beta$')
    ax.grid(alpha=.18)
    fig.savefig(FIG/'threshold_hierarchy.pdf')
    fig.savefig(FIG/'threshold_hierarchy.png',dpi=180)
    plt.close(fig)

    fig,axs=plt.subplots(1,2,figsize=(9,3.6),sharey=True,layout='constrained')
    cols={.5:'#4f8b8b',1.5:'#3769a8',3.0:'#b46a27'}
    for ax, corrected in zip(axs,[False,True]):
        for tau in [.5,1.5,3.0]:
            rrw=[z for z in rows if z['r']==2 and z['corrected']==corrected and z['tau_unit']==tau]
            ax.errorbar([z['k'] for z in rrw],[z['tv_estimate'] for z in rrw],
                        yerr=[1.96*z['standard_error'] for z in rrw],fmt='o-',
                        color=cols[tau],label=f'unit-rate tau={tau:g}',capsize=3)
            ax.axhline(rrw[0]['limiting_profile'],color=cols[tau],ls='--',lw=1)
        ax.set_xscale('log',base=4)
        ax.set(xlabel='Number of coordinates k',title='Rate correction' if corrected else 'Unit rates',
               ylim=(-.015,.9))
        ax.grid(alpha=.18)
    axs[0].set_ylabel('Total-variation distance')
    axs[0].legend(fontsize=8,frameon=False)
    fig.savefig(FIG/'finite_product_profiles.pdf')
    fig.savefig(FIG/'finite_product_profiles.png',dpi=180)
    plt.close(fig)

    summary={'seed':SEED,'python':platform.python_version(),'numpy':np.__version__,
             'scipy':scipy.__version__,'sympy':sp.__version__,
             'exact_symbolic_moments':exact,'normalizer_checks':quadrature,
             'experiment_rows':len(rows),'samples_per_row':samples,
             'scope':'Finite exact tilted products only; not rare-event samples or proof verification.',
             'algebra_checks_passed':True,'normalizer_checks_passed':True,
             'gamma_rate_identity_passed':True}
    (DATA/'verification.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps({'checks':'passed','rows':len(rows),'data':str(DATA),'figures':str(FIG)}))

if __name__=='__main__':
    main()

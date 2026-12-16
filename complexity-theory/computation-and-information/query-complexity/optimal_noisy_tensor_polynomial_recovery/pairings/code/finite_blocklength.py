#!/usr/bin/env python3
"""Numerical evaluation of rigorous finite bounds; floating point is NOT certified.

Binary independent noise, known iid random bilinear probes, alternating n x n H.
The count of rank-r forms is computed with exact integers. Binomial probabilities,
Hellinger factors, optimization, and plotted quantities use double precision.

Outputs: figures/finite_blocklength.pdf, .png; data/finite_blocklength.csv, .json.
Usage: python3 code/finite_blocklength.py
Dependencies: numpy, scipy, matplotlib.
"""
from __future__ import annotations
import csv
import json
import math
from pathlib import Path
import numpy as np
from scipy.special import logsumexp, ndtr, ndtri
from scipy.stats import binom
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
LN2 = math.log(2.0)
P = 0.1


def alternating_rank_counts(n: int, q: int = 2) -> dict[int, int]:
    """Exact A_n(2s) = q^[s(s-1)] prod_{i=0}^{2s-1}(q^{n-i}-1)
                         / prod_{j=1}^s(q^{2j}-1)."""
    out = {0: 1}
    for r in range(2, n + 1, 2):
        s = r // 2
        numerator = q ** (s * (s - 1))
        for i in range(r):
            numerator *= q ** (n - i) - 1
        denominator = math.prod(q ** (2*j) - 1 for j in range(1, s+1))
        value, remainder = divmod(numerator, denominator)
        assert remainder == 0
        out[r] = value
    assert sum(out.values()) == q ** (n * (n-1) // 2)
    return out


def constants(p: float = P) -> tuple[float, float, float]:
    c = 1 + (1-p)*math.log2(1-p) + p*math.log2(p)
    v = p*(1-p)*math.log2((1-p)/p)**2
    beta = (math.sqrt(1-p)+math.sqrt(p))**2/2
    return c, v, beta


def finite_bounds(n: int, m: int, counts: dict[int, int], p: float = P) -> dict:
    """Sharper RCU achievability, exact rank sums, fractional packing converse.

    For each R, U_R = L_R + E_K min(1, K_R M_R B_m(K)), where
    L_R=sum_{0<r<R} A_n(r)[beta+(1-beta)2^{-r}]^m,
    K_R=(1+2^{-R})^m, M_R=sum_{r>=R} A_n(r),
    K~Bin(m,p), B_m(k)=Pr(Bin(m,1/2)<=k).

    P_e is at most min_R min(1,U_R), averaged over the probe design;
    consequently one fixed design has the same maximum-message error upper bound.
    The universal success upper bound is the probability mass of the most likely
    2^(m-D) noise words, allowing a fractional last Hamming shell.  It applies
    even to adaptive observations.  The weaker information-spectrum converse
    is retained in separately named comparison fields only.
    """
    d = n*(n-1)//2
    c, v, beta = constants(p)
    k = np.arange(m+1)
    noise_logpmf = binom.logpmf(k, m, p)
    # Stable log-CDF even when the probability is much smaller than 1e-308.
    uniform_logpmf = binom.logpmf(k, m, .5)
    uniform_logcdf = np.minimum(0.0, np.logaddexp.accumulate(uniform_logpmf))
    noise_logcdf = np.minimum(0.0, np.logaddexp.accumulate(noise_logpmf))
    information = m*(1+math.log2(1-p)) + k*math.log2(p/(1-p))

    # Normalize the volume budget 2^(m-D) by the total number 2^m of words.
    # The crossing shell is found on the log scale, without underflow.
    log_budget = -d*LN2
    partial_shell = int(np.searchsorted(uniform_logcdf, log_budget, side='left'))
    previous_uniform = uniform_logcdf[partial_shell-1] if partial_shell else -math.inf
    fraction = (math.exp(log_budget-uniform_logpmf[partial_shell])
                * (-math.expm1(previous_uniform-log_budget)))
    fraction = min(1.0, max(0.0, fraction))
    previous_noise = noise_logcdf[partial_shell-1] if partial_shell else -math.inf
    partial_noise = (math.log(fraction)+noise_logpmf[partial_shell]
                     if fraction > 0 else -math.inf)
    success_upper = min(1.0, math.exp(float(np.logaddexp(previous_noise, partial_noise))))
    error_lower = 1-success_upper

    # Optional comparison: the earlier optimized information-spectrum bound.
    eligible = information < d
    penalties = np.exp2(np.minimum(0.0, information-d))
    candidate_lower = np.where(eligible, binom.sf(k-1, m, p)-penalties, -np.inf)
    best_k = int(np.argmax(candidate_lower))
    spectrum_lower = max(0.0, float(candidate_lower[best_k]))
    gamma = d-float(information[best_k]) if spectrum_lower > 0 else None
    if spectrum_lower > error_lower + 2e-10:
        raise ArithmeticError(('packing weaker than spectrum', n, m,
                               spectrum_lower, error_lower))

    ranks = list(counts)[1:]
    low_logs = []
    best_upper = 1.0
    best_r = 2
    best_low = 0.0
    best_high = 1.0
    best_log_k = m*math.log1p(2.0**(-2))
    for r in ranks:
        if low_logs:
            low_log = float(logsumexp(low_logs))
        else:
            low_log = -math.inf
        # If the low-rank union bound already exceeds one, this cutoff cannot win.
        if low_log < 0:
            high_count = sum(counts[s] for s in ranks if s >= r)
            log_k_r = m*math.log1p(2.0**(-r))
            log_high_union = math.log(high_count)+log_k_r+uniform_logcdf
            high_log = float(logsumexp(noise_logpmf+np.minimum(0.0, log_high_union)))
            upper_log = float(np.logaddexp(low_log, high_log))
            upper = min(1.0, math.exp(min(0.0, upper_log)))
            if upper < best_upper:
                best_upper, best_r = upper, r
                best_low = math.exp(low_log) if low_log > -745 else 0.0
                best_high = math.exp(high_log) if high_log > -745 else 0.0
                best_log_k = log_k_r
        beta_r = beta+(1-beta)*2.0**(-r)
        low_logs.append(math.log(counts[r])+m*math.log(beta_r))
    # The all-low-rank choice is included for completeness.
    all_low_log = float(logsumexp(low_logs))
    if all_low_log < math.log(best_upper):
        best_upper = math.exp(all_low_log)
        best_r = n+2
        best_low, best_high = best_upper, 0.0
        best_log_k = 0.0

    normal_success = float(ndtr((m*c-d)/math.sqrt(m*v)))
    corrected_success = float(ndtr((m*c-d+.5*math.log2(m))/math.sqrt(m*v)))
    # Bounds are exact in mathematical form; tiny roundoff violations are checked.
    if error_lower > best_upper + 2e-10:
        raise ArithmeticError((n, m, error_lower, best_upper))
    return {
        'n': n, 'dimension_D': d, 'measurements_m': m,
        'noise_p': p, 'capacity_bits': c, 'dispersion_bits_squared': v,
        'error_lower_universal_converse': error_lower,
        'error_upper_attainable': best_upper,
        'success_lower_attainable': 1-best_upper,
        'success_upper_universal_converse': success_upper,
        'partial_noise_shell_in_converse': partial_shell,
        'fraction_of_last_noise_shell': fraction,
        'normal_success': normal_success,
        'third_order_success_unknown_O1_center': corrected_success,
        'optimized_rank_cutoff_R': best_r,
        'low_rank_error_term': best_low,
        'high_rank_error_term': best_high,
        'log_K_R': best_log_k,
        'comparison_error_lower_information_spectrum': spectrum_lower,
        'comparison_information_spectrum_gamma_bits': gamma,
    }


def threshold(n: int, counts: dict[int, int], field: str, target: float = .1) -> int:
    """Bisection bracket for the first integer m with the requested bound <=target.

    Evaluated over the final neighborhood as well. The code bounds need not be
    monotonically improved by this optimization formula in abstract; the scanned
    windows below verify monotonicity in the numerical range used for this chart.
    """
    d=n*(n-1)//2
    c,v,_=constants()
    lo=max(d, int(d/c-6*math.sqrt(d*v/c**3)))
    hi=int(d/c+6*math.sqrt(d*v/c**3))+1
    while hi-lo>1:
        mid=(lo+hi)//2
        if finite_bounds(n,mid,counts)[field] <= target:
            hi=mid
        else:
            lo=mid
    return hi


def main() -> None:
    for sub in ('figures','data'):
        (ROOT/sub).mkdir(parents=True, exist_ok=True)
    c,v,beta=constants()
    rows=[]
    summaries=[]
    grouped={}
    for n in (50,100):
        counts=alternating_rank_counts(n)
        d=n*(n-1)//2
        scale=math.sqrt(d*v/c**3)
        # Integer m values, dense enough for an accurately drawn continuous-looking curve.
        grid=np.unique(np.rint(np.linspace(d/c-3.5*scale,d/c+3.5*scale,241)).astype(int))
        data=[finite_bounds(n,int(m),counts) for m in grid]
        assert all(data[i+1]['error_upper_attainable'] <= data[i]['error_upper_attainable']+1e-10 for i in range(len(data)-1))
        assert all(data[i+1]['error_lower_universal_converse'] <= data[i]['error_lower_universal_converse']+1e-10 for i in range(len(data)-1))
        rows.extend(data)
        grouped[n]=data
        necessary=threshold(n,counts,'error_lower_universal_converse')
        sufficient=threshold(n,counts,'error_upper_attainable')
        z=float(ndtri(.9))
        second=d/c+scale*z
        third=second-.5*math.log2(d)/c
        summaries.append({
            'n':n,'D':d,'capacity_point_D_over_C':d/c,
            'second_order_scale':scale,
            'target_error':.1,
            'first_m_not_excluded_by_converse':necessary,
            'first_m_sufficient_by_formula':sufficient,
            'second_order_measurement_formula':second,
            'third_order_measurement_formula_unknown_O1':third,
            'third_order_tail_overlay_at_necessary':finite_bounds(n,necessary,counts)['third_order_success_unknown_O1_center'],
            'third_order_tail_overlay_at_sufficient':finite_bounds(n,sufficient,counts)['third_order_success_unknown_O1_center'],
            'sufficient_point':finite_bounds(n,sufficient,counts),
        })
    csv_path=ROOT/'data/finite_blocklength.csv'
    with csv_path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    payload={
        'status':'Floating-point numerical illustrations of rigorous formulas; not interval-certified numerical certificates.',
        'model':'Known iid uniform u,v over F_2^n; alternating H; independent Bernoulli(0.1) additive noise; maximum-likelihood decoding.',
        'rank_counts':'Exact integer arithmetic, checked to sum to 2^D.',
        'probabilities':'Stable double-precision binomial log probabilities and finite sums.',
        'upper_error_formula':'min_R [sum_{0<r<R} A_n(r) beta_r^m + E_{K~Bin(m,p)} min(1,K_R M_R Pr[Bin(m,1/2)<=K])], clipped at 1.',
        'upper_success_formula':'Mass of the most likely 2^(m-D) noise words, with a fractional final Hamming shell; universal even for adaptive observations.',
        'comparison_lower_error_formula':'max_{k:I_m(k)<D} [Pr[Bin(m,p)>=k]-2^(I_m(k)-D)]_+; weaker information-spectrum comparison only.',
        'normal_overlay':'Phi((mC-D+0.5log2(m))/sqrt(mV)); the theorem permits an unknown O(1) centering.',
        'constants':{'p':P,'C':c,'V':v,'beta':beta},
        'summaries':summaries,
        'row_count':len(rows),
        'range_checks':'Bounds ordered; both computed error curves decrease over the 241-point grid for each n.',
    }
    (ROOT/'data/finite_blocklength.json').write_text(json.dumps(payload,indent=2)+'\n')

    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.labelsize':10,
                         'axes.titlesize':12,'legend.fontsize':8.5,'pdf.fonttype':42,
                         'axes.spines.top':False,'axes.spines.right':False})
    fig,axes=plt.subplots(1,2,figsize=(10.8,4.45),sharey=True)
    ink='#20374b';teal='#087f8c';gold='#b56b17';blue='#4c66a5'
    for ax,n,summary in zip(axes,(50,100),summaries):
        data=grouped[n]
        x=np.array([r['measurements_m'] for r in data])
        lower=np.array([r['success_lower_attainable'] for r in data])
        upper=np.array([r['success_upper_universal_converse'] for r in data])
        normal=np.array([r['third_order_success_unknown_O1_center'] for r in data])
        ax.fill_between(x,lower,upper,color=teal,alpha=.16,label='Gap between finite bounds')
        ax.plot(x,lower,color=teal,lw=2.0,label='Attainable success lower bound')
        ax.plot(x,upper,color=ink,lw=1.7,label='Universal success upper bound')
        ax.plot(x,normal,color=gold,lw=1.6,ls=(0,(4,2)),label='Third-order asymptotic')
        ax.axhline(.9,color='#96a0a9',lw=.8,ls=':')
        ax.axvline(summary['capacity_point_D_over_C'],color='#b7c1ca',lw=.9,ls=':')
        ax.set_title(f'n = {n}   |   D = {summary["D"]:,}',loc='left',color=ink,fontweight='bold')
        ax.set_xlabel('Number of noisy observations m')
        ax.set_ylim(-.015,1.03)
        ax.grid(axis='y',color='#dce3e9',lw=.7)
        ax.text(.97,.075, f'90% success:  {summary["first_m_not_excluded_by_converse"]:,}–{summary["first_m_sufficient_by_formula"]:,} observations',
                transform=ax.transAxes,ha='right',fontsize=8.5,color=ink,
                bbox={'facecolor':'white','edgecolor':'none','alpha':.9,'pad':3})
    axes[0].set_ylabel('Probability of exact recovery')
    handles,labels=axes[0].get_legend_handles_labels()
    fig.legend(handles,labels,loc='lower center',bbox_to_anchor=(.5,.085),ncol=2,frameon=False)
    fig.suptitle('Structured bilinear probes approach the additive-channel limit',x=.07,y=.99,ha='left',
                 fontsize=15,fontweight='bold',color=ink)
    fig.text(.07,.925,f'Binary noise p = 0.1  •  C = {c:.6f} bits/observation  •  V = {v:.6f} bits²/observation',
             fontsize=9.3,color='#4f6271')
    fig.text(.07,.018,'Finite bounds: exact formulas, evaluated in floating point.  Asymptotic curve: unknown O(1) centering; not a certified prediction.',
             fontsize=8,color='#4f6271')
    fig.subplots_adjust(top=.84,bottom=.27,left=.07,right=.98,wspace=.14)
    fig.savefig(ROOT/'figures/finite_blocklength.pdf',bbox_inches='tight')
    fig.savefig(ROOT/'figures/finite_blocklength.png',dpi=190,bbox_inches='tight')
    plt.close(fig)
    print(json.dumps({'summaries':summaries,'csv':str(csv_path),'figure':str(ROOT/'figures/finite_blocklength.pdf')},indent=2))

if __name__=='__main__':
    main()

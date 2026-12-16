#!/usr/bin/env python3
"""Finite-state checks for the fixed-colour allocation theorem.
Requires Python 3 and NumPy. No network, random samples, or GRH oracle.
The large-state calculations use floating point; only the small tuple counts
are exact integers. Run: python verify.py
"""
import csv
import itertools
import math
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent


def group(moduli):
    elems = list(itertools.product(*(range(m) for m in moduli)))
    index = {x: j for j, x in enumerate(elems)}
    d = len(elems)
    add = np.array([[index[tuple((a+b) % m for a,b,m in zip(x,y,moduli))]
                     for y in elems] for x in elems], dtype=int)
    chars = np.array([[np.exp(2j*np.pi*sum(a*b/m for a,b,m in zip(x,y,moduli)))
                       for y in elems] for x in elems])
    return elems, add, chars


def compositions(n, d):
    if d == 1:
        yield (n,)
    else:
        for k in range(n+1):
            for rest in compositions(n-k, d-1):
                yield (k,) + rest


def histogram_model(moduli, r, counts):
    elems, add, chars = group(moduli)
    d = len(elems)
    states = list(compositions(r,d))
    ids = {h:i for i,h in enumerate(states)}
    H = np.array(states, dtype=np.int64)
    probs = H.astype(float)/r
    result = np.zeros(len(states)); result[ids[(r,)+(0,)*(d-1)]] = 1
    for x, count in enumerate(counts, 1):
        if not count:
            continue
        dest = np.zeros((len(states),d), dtype=np.int64)
        for i,h in enumerate(states):
            for j,hj in enumerate(h):
                if hj:
                    hh = list(h); hh[j]-=1; hh[add[j,x]]+=1
                    dest[i,j] = ids[tuple(hh)]
        for _ in range(count):
            result = np.bincount(dest.ravel(), weights=(probs*result[:,None]).ravel(),
                                 minlength=len(states))
    elements = np.array(elems)
    total = np.array(counts)@elements[1:] % np.array(moduli)
    on_fibre = np.all((H@elements % np.array(moduli)) == total, axis=1)
    assert abs(result.sum()-1)<2e-12
    assert np.sum(result[~on_fibre])<1e-13
    rates=np.array(counts)/r
    alpha=np.exp((chars[:,1:]-1)@rates)
    mu=(chars.conj().T@alpha/d).real
    assert min(mu)>-1e-14 and abs(mu.sum()-1)<1e-12
    # In experiment cases all one-box masses are strictly positive.
    assert min(mu)>0
    h=H[on_fibre]
    lg=np.array([math.lgamma(j+1) for j in range(r+1)])
    log_mult=lg[r]-lg[h].sum(axis=1)
    U=np.exp(log_mult-(r-1)*math.log(d))
    Q=np.exp(log_mult+h@np.log(mu)); Q/=Q.sum()
    P=result[on_fibre]
    assert abs(U.sum()-1)<1e-11 and abs(Q.sum()-1)<1e-12
    sigma=math.sqrt(r*np.sum(np.abs(alpha[1:])**2))
    tv=lambda a,b: np.sum(np.abs(a-b))/2
    return (tv(P,U), math.erf(sigma/(2*math.sqrt(2))), tv(P,Q),
            math.sqrt(np.sum((P-Q)**2/U)), np.sum((P-U)**2/U), sigma,
            H, result)


def check_small():
    """Full labelled enumeration, exact integer multiplicities, all Fourier tuples."""
    cases=0; coeffs=0; max_err=0.
    for moduli in [(2,), (3,), (4,), (2,2)]:
        elems, add, chars = group(moduli); d=len(elems)
        for r in [2,3,4]:
            for counts in itertools.product(range(3),repeat=d-1):
                if not (1<=sum(counts)<=5): continue
                colours=[x for x,c in enumerate(counts,1) for _ in range(c)]
                # Exhaustively assign each labelled item to a box.
                dist=Counter()
                for slots in itertools.product(range(r),repeat=len(colours)):
                    z=[0]*r
                    for j,x in zip(slots,colours): z[j]=add[z[j],x]
                    dist[tuple(z)]+=1
                den=r**len(colours)
                # Exact count via a different dynamic programming recurrence.
                dp={(0,)*r:1}
                for x in colours:
                    nd=defaultdict(int)
                    for z,v in dp.items():
                        for j in range(r):
                            zz=list(z); zz[j]=add[zz[j],x]; nd[tuple(zz)]+=v
                    dp=nd
                assert dist==dp and sum(dist.values())==den
                z=np.array(list(dist)); prob=np.array(list(dist.values()))/den
                # Conditional Poisson identity: directly sum the product law on H_b.
                total=0
                for x in colours: total=add[total,x]
                fibre=np.array([zz for zz in itertools.product(range(d),repeat=r)
                                if sum_fibre(zz,add)==total])
                alpha=np.exp((chars[:,1:]-1)@ (np.array(counts)/r))
                mu=(chars.conj().T@alpha/d).real
                qprob=mu[fibre].prod(axis=1); qprob/=qprob.sum()
                D=np.sum(chars[:,total].conj()*alpha**r)
                for tt in itertools.product(range(d),repeat=r):
                    t=np.array(tt)
                    direct=np.dot(prob,chars[t,z].prod(axis=1))
                    formula=np.prod(chars[t,1:].mean(axis=0)**counts)
                    qdirect=np.dot(qprob,chars[t,fibre].prod(axis=1))
                    # Enumerated group addition is also character multiplication.
                    qformula=sum(chars[psi,total].conj()*np.prod(alpha[add[psi,t]])
                                 for psi in range(d))/D
                    err=max(abs(direct-formula),abs(qdirect-qformula))
                    assert err<2e-11, (moduli,r,counts,tt,err)
                    max_err=max(max_err,err); coeffs+=1
                # Histogram DP check for full-generating cases (positive mu).
                if min(mu)>1e-13:
                    *_, hist, histprob=histogram_model(moduli,r,counts)
                    expect=Counter()
                    for zz,v in dist.items(): expect[tuple(np.bincount(zz,minlength=d))]+=v
                    for hh,pp in zip(hist,histprob):
                        assert abs(pp-expect[tuple(hh)]/den)<2e-12
                cases+=1
    return cases,coeffs,max_err


def sum_fibre(z,add):
    b=0
    for x in z: b=add[b,x]
    return b


def experiments():
    # (name, invariant factors, rates indexed by nonidentity elements)
    configurations=[('C2: generator',(2,),[1]), ('C3: generator',(3,),[1,0]),
                    ('C4: generator',(4,),[1,0,0]), ('C4: two colours',(4,),[1,1,0]),
                    ('C2^2: all colours',(2,2),[1,1,1])]
    rows=[]
    for name,moduli,w in configurations:
        _,_,chars=group(moduli); w=np.array(w)
        g=(1-chars[1:,1:].real)@w; gamma=min(g)
        J=int(np.sum(np.isclose(g,gamma)))
        for r in (8,16,32,64):
            c=0.
            counts=np.maximum(0,np.rint(r*w*(math.log(r)/(2*gamma)+c))).astype(int)
            tv,profile,delta,l2,chi2,sigma,*_=histogram_model(moduli,r,counts)
            rows.append(dict(group=name,blocks=r,counts=';'.join(map(str,counts)),gamma=gamma,
                             slow_characters=J,sigma=sigma,tv_to_uniform=tv,
                             predicted_current_profile=profile,tv_to_conditioned_poisson=delta,
                             relative_l2_error=l2,chi_square=chi2,
                             limiting_profile=math.erf(math.sqrt(J)*math.exp(-gamma*c)/(2*math.sqrt(2)))))
    with (ROOT/'experiments.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0])); writer.writeheader(); writer.writerows(rows)
    return rows


if __name__=='__main__':
    cases,coeffs,err=check_small()
    rows=experiments()
    summary=[f'PASS: {cases} small allocation cases; exact labelled counts equal integer DP.',
             f'PASS: {coeffs} Fourier tuples checked for both exact and conditioned Poisson laws.',
             f'Maximum absolute numerical Fourier discrepancy: {err:.3e}.',
             f'PASS: {len(rows)} deterministic histogram experiments, mass and fibre constraints checked.',
             'Numerical experiments (at r=64; counts rounded to nearest integers):']
    for row in rows:
        if row['blocks']==64:
            summary.append(f"  {row['group']}: TV={row['tv_to_uniform']:.6f}, current Gaussian prediction={row['predicted_current_profile']:.6f}, TV to conditional Poisson={row['tv_to_conditioned_poisson']:.6f}, L2 error={row['relative_l2_error']:.6f}")
    summary.append('These are numerical sanity checks, not a formal verification or a proof of novelty.')
    (ROOT/'verification.txt').write_text('\n'.join(summary)+'\n')
    print('\n'.join(summary))

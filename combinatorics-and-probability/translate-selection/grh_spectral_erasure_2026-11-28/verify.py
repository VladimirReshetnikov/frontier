#!/usr/bin/env python3
"""Reproducible checks for spectral_erasure.tex.
Exact coordinate cases use fractions. Floating checks are diagnostic only.
Requires Python 3.10+ and NumPy for the numerical section.
"""
from fractions import Fraction as F
from itertools import combinations
from math import comb, sqrt, prod
import json
import numpy as np


def ceil(x):
    return -(-x.numerator // x.denominator)


def coordinate_checks():
    tests = 0
    sharp_cases = []
    for m in range(2, 6):
        for k in range(1, m):
            sets = list(combinations(range(m), k))
            N = len(sets)
            # Verify the exact compressed overlap matrix. The full label space
            # can be S_m: every k-subset then has the same multiplicity.
            beta = F(m-k, k*(m-1))
            for i in range(m):
                for j in range(m):
                    val = F(m*sum(i in s and j in s for s in sets), N*k*k)
                    assert val == (F(1,k) if i==j else F(k-1,k*(m-1)))
            assert F(1,k) - F(k-1,k*(m-1)) == beta
            assert F(1,k) + (m-1)*F(k-1,k*(m-1)) == 1
            for cblock in (1,2,3):
                r=m*cblock
                threshold=F(cblock, cblock+(r-cblock)*beta)
                assert threshold == F(k,m)
                sharp_cases.append(dict(m=m,k=k,block_dimension=cblock,r=r,
                                        gap=str(1-beta), deletion=str(threshold)))
                for mask in range(1<<N):
                    selected=[s for i,s in enumerate(sets) if (mask>>i)&1]
                    p=F(len(selected),N); delta=1-p
                    diag=[]
                    for j in range(m):
                        val=F(m*sum(j in s for s in selected),N*k)
                        diag.extend([val]*cblock)
                    diag.sort()
                    f=sum(t>0 for t in diag)
                    assert sum(diag)==p*r and all(0<=t<=1 for t in diag)
                    if p:
                        assert f>=ceil(r*p/(1-(1-beta)*delta))
                    for c in range(1,r+1):
                        if f<=r-c:
                            assert delta>=F(c)/(c+(r-c)*beta)
                            assert delta>=F(c)/(min(c,k*cblock)*F(m,k))
                        deficit=p*c-sum(diag[:c])
                        if deficit>0:
                            assert deficit**2<=p*delta*beta*c*(r-c)
                    # Eigenvalue/volume bound (using floats only for sqrt/log).
                    L=float(p)-sqrt(float(p*delta*beta*(r-1)))
                    if 0<L<1-1e-12:
                        det=prod(float(t) for t in diag)
                        assert det+1e-12>=L**(float(delta)*r/(1-L))
                    tests+=1
                selected=[s for s in sets if 0 not in s]
                assert 1-F(len(selected),N)==threshold
                assert len(set().union(*map(set,selected)))==m-1
    return {"exact_retained_family_cases":tests,"sharp_examples":sharp_cases}


def random_orbit_checks():
    rng=np.random.default_rng(20261128)
    count=0
    worst_margin=0.0
    for N in (5,7,11,13):
        for _ in range(20):
            r=int(rng.integers(2,min(N,7)+1))
            h=int(rng.integers(1,r+1))
            freq=rng.choice(N,r,replace=False)
            C=rng.normal(size=(r,h))+1j*rng.normal(size=(r,h))
            # Multiplicity-free diagonal action: average covariance is diagonal.
            C=C/np.linalg.norm(C,axis=1)[:,None]
            U=np.exp(2j*np.pi*np.arange(N)[:,None]*freq[None,:]/N)
            D=U[:,:,None]*C[None,:,:]
            A=D@D.conj().transpose(0,2,1)
            assert np.max(np.abs(A.mean(axis=0)-np.eye(r)))<1e-10
            Q=np.einsum('gij,hji->gh',A,A).real/(N*r)
            assert np.max(np.abs(Q.sum(axis=1)-1))<1e-10
            vals=np.linalg.eigvalsh(Q)
            assert vals[0]>-1e-10 and abs(vals[-1]-1)<1e-10
            beta=max(0.,min(1.,float(vals[-2])))
            V=float(np.linalg.norm(A[0]-np.eye(r))**2)
            # Two observations per residue, with independently varied weights.
            labels=np.repeat(np.arange(N),2)
            for sample in range(24):
                weights=rng.dirichlet(np.ones(2*N))
                nu=np.bincount(labels,weights,minlength=N)
                eta=float(np.max(np.abs(np.fft.fft(nu)[1:])))
                mask=rng.random(2*N)>rng.random()
                p=float(weights[mask].sum()); delta=max(0.,1-p)
                K=np.einsum('g,gij->ij',weights*mask,A[labels])
                ev=np.linalg.eigvalsh(K)
                for c in range(1,r+1):
                    qc=c*(1-c/r)
                    mc=c-eta*sqrt(V*qc)
                    sc2=(r*beta+eta*V)*qc
                    bound=p*mc-sqrt(max(0.,p*delta*sc2))
                    margin=float(ev[:c].sum()-bound)
                    worst_margin=min(worst_margin,margin)
                    assert margin>=-1e-9
                    if ev[c-1]<1e-10 and mc>0:
                        assert delta+1e-9>=mc**2/(mc**2+sc2)
                count+=1
    return {"numerical_nonuniform_cases":count,"minimum_signed_margin_capped_at_zero":worst_margin}


def frequency_checks():
    # Additive exponents index multiplicative characters of a cyclic group.
    rows=[]
    for N,S in [(3,[0,1]),(7,[0,1,3]),(28,[0,1,3,7]),(12,[0,1,2,3]),(12,[0,3,6,9])]:
        r=len(S)
        multiplicities=[sum((x-y)%N==i for x in S for y in S) for i in range(N)]
        L=max(multiplicities[1:])
        assert sum(multiplicities)==r*r
        D=np.exp(2j*np.pi*np.arange(N)[:,None]*np.array(S)[None,:]/N)
        Q=np.abs(D@D.conj().T)**2/(N*r)
        assert np.allclose(np.linalg.eigvalsh(Q), sorted(x/r for x in multiplicities))
        rows.append(dict(N=N,support=S,difference_multiplicity=L,
                         gap=str(1-F(L,r)),uniform_support_bound=str(1/(1+F(L)*(1-F(1,r))))))
    return rows


if __name__=='__main__':
    results={"status":"PASS", "coordinate":coordinate_checks(),
             "nonuniform":random_orbit_checks(),"frequencies":frequency_checks()}
    print(json.dumps(results,indent=2))

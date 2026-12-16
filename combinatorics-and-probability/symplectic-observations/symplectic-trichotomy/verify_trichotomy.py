#!/usr/bin/env python3
"""Reproduce finite exact checks and diagnostic simulations for the paper.

Exact checks use only Python's standard library. Diagnostics additionally use
NumPy and may be disabled with --exact-only. No Monte Carlo statement is used
as a proof. The source formulas are tested against independent enumeration of
nonzero-vector assignments, including a nonprime field (F_4).
"""
from __future__ import annotations

import argparse
from collections import Counter
from fractions import Fraction as F
from itertools import product
import json
import math
from pathlib import Path


def power(q: int, e: int) -> F:
    return F(q ** e) if e >= 0 else F(1, q ** (-e))


def groups(q: int, n: int, ell: int):
    """(label, Q mass, likelihood) for the complete grouped experiment."""
    N = q ** (2*n)
    p0 = F(N-q, q*(N-1))
    pnon = F((q-1)*N, q*(N-1))
    out = []
    if ell % 2:
        k = (ell-1)//2
        for z in range(ell+1):
            mass = math.comb(ell,z)*p0**z*pnon**(ell-z)
            u = F(1,N**k)*(F((q-1)*N,N-q)**z)*((-1)**(ell-z))
            out.append((f"z={z}", mass, 1+u))
    else:
        k = ell//2
        for z in range(1,ell+1):
            mass = math.comb(ell,z)*p0**z*pnon**(ell-z)
            u = F(N-q,(q-1)*N**k)*F((q-1)*N,N-q)**z*((-1)**z)
            out.append((f"z={z}", mass, 1+u))
        for resonant in (True,False):
            mass = pnon**ell*F(1 if resonant else q-2,q-1)
            K = F(1+q**k*((q-1)*int(resonant)-1),q-1)
            u = F(1,N**k)*((N-1)*K-1)
            out.append(("resonant" if resonant else "other_nonzero",mass,1+u))
    return out


def exact_chi(q: int, n: int, ell: int) -> F:
    N = q**(2*n)
    if ell % 2:
        return F((q-1)**ell*N,(N-q)**ell)
    return (q-1)**(ell-2)*(power(N-q,2-ell)+(q-2)*power(N-1,2-ell))


class Field:
    def __init__(self,q: int):
        self.q=q
        assert q==4 or all(q%p for p in range(2,math.isqrt(q)+1)), q

    def add(self,a,b):
        return a^b if self.q==4 else (a+b)%self.q

    def sub(self,a,b):
        return a^b if self.q==4 else (a-b)%self.q

    def mul(self,a,b):
        if self.q!=4:
            return (a*b)%self.q
        # F_4 = F_2[T]/(T^2+T+1); binary encoding of coefficients.
        v=0
        while b:
            if b&1:
                v^=a
            b>>=1
            a<<=1
            if a&4:
                a^=7
        return v


def predicted_point(q,n,labels,field):
    N=q**(2*n)
    ell=len(labels)
    z=labels.count(0)
    pi=F(N-q,q*(N-1))**z*F(N,q*(N-1))**(ell-z)
    prodkap=(q-1)**z*(-1)**(ell-z)
    if ell%2:
        k=(ell-1)//2
        diff=F(N**(k+1)*prodkap,q**ell*(N-1)**ell)
    else:
        k=ell//2
        if z:
            K=F(prodkap,q-1)
        else:
            odd=even=1
            for j,a in enumerate(labels):
                if j%2:
                    even=field.mul(even,a)
                else:
                    odd=field.mul(odd,a)
            if k%2:
                even=field.sub(0,even)
            resonant=odd==even
            K=F(1+q**k*((q-1)*int(resonant)-1),q-1)
        diff=F(N**k,q**ell*(N-1)**ell)*((N-1)*K-prodkap)
    return pi+diff


def enumerate_vectors(q,n,ell):
    fld=Field(q)
    vectors=[v for v in product(range(q),repeat=2*n) if any(v)]
    M=len(vectors)
    pair=[]
    for x in vectors:
        row=[]
        for y in vectors:
            b=0
            for i in range(n):
                b=fld.add(b,fld.sub(fld.mul(x[2*i],y[2*i+1]),fld.mul(x[2*i+1],y[2*i])))
            row.append(b)
        pair.append(row)
    counts=Counter()
    for vertices in product(range(M),repeat=ell):
        labels=tuple(pair[vertices[i]][vertices[(i+1)%ell]] for i in range(ell))
        counts[labels]+=1
    denominator=M**ell
    checked=0
    for labels in product(range(q),repeat=ell):
        actual=F(counts[labels],denominator)
        expected=predicted_point(q,n,labels,fld)
        assert actual==expected,(q,n,ell,labels,actual,expected)
        checked+=1
    return {"q":q,"half_dimension":n,"cycle_length":ell,
            "vector_assignments":denominator,"label_probabilities":checked,
            "status":"pass"}


def poisson_profile(t):
    if t==0:
        return 0.0
    stop=math.floor(t/math.log(2))
    return math.exp(-t)*sum(t**j/math.factorial(j) for j in range(stop+1))-math.exp(-2*t)*sum((2*t)**j/math.factorial(j) for j in range(stop+1))


def limit_profile(ell,n,t):
    if n>=2 or (ell%2==0 and ell>=6):
        return math.erf(math.sqrt(t)/(2*math.sqrt(2)))
    if ell==4:
        return poisson_profile(t)
    return -math.expm1(-ell*t)


def scale_exponent(ell,n):
    if n>=2:
        return (ell-1 if ell%2 else ell-2)*(2*n-1)-1
    return ell-1 if ell%2 else ell-3


def simulation(q,n,ell,t,samples,rng):
    import numpy as np
    gg=groups(q,n,ell)
    probs=np.array([float(mass) for _,mass,_ in gg])
    probs[-1]=1-sum(probs[:-1])
    m=round(t*q**scale_exponent(ell,n))
    counts=rng.multinomial(m,probs,size=samples)
    log_increments=np.array([math.log1p(float(L-1)) if L else 0 for _,_,L in gg])
    log_likelihood=counts@log_increments
    bad=np.zeros(samples,dtype=bool)
    for j,(_,_,L) in enumerate(gg):
        if L==0:
            bad|=counts[:,j]>0
    log_likelihood[bad]=-np.inf
    score=np.zeros(samples)
    negative=log_likelihood<0
    score[negative]=-np.expm1(log_likelihood[negative])
    estimate=float(np.mean(score))
    error=float(np.std(score,ddof=1)/math.sqrt(samples))
    return {"q":q,"half_dimension":n,"cycle_length":ell,
            "cycles":m,"normalized_cycles":m/q**scale_exponent(ell,n),
            "total_variation_estimate":estimate,"monte_carlo_standard_error":error,
            "limiting_profile":limit_profile(ell,n,t),"samples":samples,
            "diagnostic_only":True}


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--exact-only",action="store_true")
    parser.add_argument("--samples",type=int,default=100000)
    parser.add_argument("--output",default="verification.json")
    args=parser.parse_args()
    result={"source_commit":"ef7dd0cf7be1ded73d26ec52e8b00e030a50c792",
            "seed":20261129,"finite_checks":{},"diagnostics":[]}
    parameters=0
    odd_identity=0
    for q in (2,3,4,5,7,8,9,11,16,25,31,64,127):
        for n in (1,2,3):
            for ell in range(3,13):
                gg=groups(q,n,ell)
                assert sum(p for _,p,_ in gg)==1
                assert sum(p*L for _,p,L in gg)==1
                assert all(p>=0 and L>=0 for _,p,L in gg if p)
                v=sum(p*(L-1)**2 for _,p,L in gg)
                assert v==exact_chi(q,n,ell),(q,n,ell,v,exact_chi(q,n,ell))
                if n==1 and ell%2:
                    assert v==power(q,2-ell)
                    tv=sum(p*abs(L-1) for _,p,L in gg)/2
                    assert tv==F(2**(ell-1)*q,(q+1)**ell)
                    odd_identity+=1
                parameters+=1
    result["finite_checks"]["grouped_parameter_cases"]=parameters
    result["finite_checks"]["dimension_two_odd_identities"]=odd_identity
    cases=[(2,1,l) for l in (3,4,5,6,7,8)]
    cases += [(3,1,l) for l in (3,4,5)]
    cases += [(4,1,l) for l in (3,4)]
    cases += [(5,1,l) for l in (3,4)]
    cases += [(2,2,l) for l in (3,4)]
    enumeration=[]
    for q,n,ell in cases:
        enumeration.append(enumerate_vectors(q,n,ell))
        print("enumeration passed",q,n,ell,flush=True)
    result["finite_checks"]["independent_enumeration"]=enumeration
    result["finite_checks"]["total_vector_assignments"]=sum(c["vector_assignments"] for c in enumeration)
    result["finite_checks"]["total_label_probabilities"]=sum(c["label_probabilities"] for c in enumeration)
    result["finite_checks"]["status"]="all passed"
    if not args.exact_only:
        import numpy as np
        rng=np.random.default_rng(result["seed"])
        for n,ell in ((1,3),(1,4),(1,6),(2,3),(2,4)):
            for q in (7,31,127):
                record=simulation(q,n,ell,1.0,args.samples,rng)
                result["diagnostics"].append(record)
                print("diagnostic",q,n,ell,record["total_variation_estimate"],
                      "+/-",record["monte_carlo_standard_error"],
                      "limit",record["limiting_profile"],flush=True)
    Path(args.output).write_text(json.dumps(result,indent=2)+"\n")
    print("All exact checks passed; output:",args.output)


if __name__=="__main__":
    main()

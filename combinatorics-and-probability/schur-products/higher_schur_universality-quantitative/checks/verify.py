#!/usr/bin/env python3
"""Exact finite checks and illustrative Monte Carlo for kernel universality.

Uses only Python's standard library. Run:
    python3 verify.py --output results.json
Use --quick to omit Monte Carlo. Finite tests do not prove the asymptotic
universality theorem or independently verify the external partition-rank theorem.
"""
from __future__ import annotations
import argparse
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
import json
import math
from pathlib import Path
import random
import sys
import time


class Field:
    def __init__(self, q):
        assert q in (2, 3, 4)
        self.q = q
        self.p = 2 if q in (2, 4) else 3
        self.add = [[(a ^ b) if q in (2, 4) else (a+b) % 3 for b in range(q)] for a in range(q)]
        self.mul = [[self._mul(a,b) for b in range(q)] for a in range(q)]
        self.neg = [a if self.p == 2 else (-a) % 3 for a in range(q)]
        self.inv = [0] + [next(b for b in range(1,q) if self.mul[a][b] == 1) for a in range(1,q)]
    def _mul(self,a,b):
        if self.q != 4: return (a*b) % self.q
        v = 0
        while b:
            if b & 1: v ^= a
            b >>= 1
            a <<= 1
            if a & 4: a ^= 7  # F_4 = F_2[t]/(t^2+t+1)
        return v
    def pow(self,a,n):
        v=1
        for _ in range(n): v=self.mul[v][a]
        return v
    def trace(self,a):
        if self.q != 4: return a
        t=self.add[a][self.mul[a][a]]
        assert t in (0,1)
        return t


def gaussian(n,k,q):
    if not 0 <= k <= n: return 0
    k=min(k,n-k)
    v=Fraction(1)
    for i in range(k): v *= Fraction(q**(n-i)-1,q**(k-i)-1)
    assert v.denominator == 1
    return v.numerator


def gamma(n,q):
    v=Fraction(1)
    for i in range(1,n+1): v *= 1-Fraction(1,q**i)
    return v


def nullity_prob(D,N,k,q):
    if k < max(0,D-N) or k > D: return Fraction(0)
    u=N-D
    return (Fraction(1,q**(k*(k+u))) * gamma(D,q)*gamma(N,q)
            /(gamma(k,q)*gamma(k+u,q)*gamma(D-k,q)))


def rank_field(rows,D,F):
    pivots={}
    for source in rows:
        row=list(source)
        for p,b in sorted(pivots.items()):
            if row[p]:
                f=F.neg[row[p]]
                row=[F.add[x][F.mul[f][y]] for x,y in zip(row,b)]
        p=next((j for j,v in enumerate(row) if v),None)
        if p is not None:
            v=F.inv[row[p]]
            pivots[p]=[F.mul[v][x] for x in row]
    return len(pivots)


def compositions(total,m):
    if m == 0:
        if total == 0: yield ()
        return
    if m == 1:
        yield (total,); return
    for a in range(total+1):
        for rest in compositions(total-a,m-1): yield (a,)+rest


def reduced_homogeneous(m,d,q):
    return sorted({tuple(0 if a == 0 else 1+(a-1)%(q-1) for a in v)
                   for v in compositions(d,m)})


def predicted_basis(m,d,q):
    return sorted(v for e in range(1,d+1) if (e-d)%(q-1) == 0
                  for v in compositions(e,m) if max(v,default=0)<q)


def eval_monomial(alpha,x,F):
    v=1
    for a,z in zip(alpha,x): v=F.mul[v][F.pow(z,a)]
    return v


def eval_polynomial(poly,x,F):
    v=0
    for alpha,c in poly.items(): v=F.add[v][F.mul[c][eval_monomial(alpha,x,F)]]
    return v


def check_gaussian_identity():
    checks=0
    for q in (2,3,4,5):
        for b in range(13):
            for L in range(15):
                lhs=sum((-1)**j*q**(j*(j-1)//2)*gaussian(b,j,q) for j in range(L+1))
                rhs=1 if b == 0 else (-1)**L*q**(L*(L+1)//2)*gaussian(b-1,L,q)
                assert lhs == rhs, (q,b,L,lhs,rhs)
                checks += 1
    return {"status":"pass","identities_checked":checks,"fields_or_q_values":[2,3,4,5],"b_max":12,"L_max":14}


def check_uniform_matrix_formula():
    cases=[]
    for q,maxD,maxN in ((2,3,3),(3,2,3),(4,2,2)):
        F=Field(q)
        for D in range(1,maxD+1):
            for N in range(maxN+1):
                counts=Counter()
                for entries in product(range(q),repeat=D*N):
                    rows=[entries[j*D:(j+1)*D] for j in range(N)]
                    counts[D-rank_field(rows,D,F)] += 1
                total=q**(D*N)
                for k in range(D+1):
                    assert Fraction(counts[k],total)==nullity_prob(D,N,k,q),(q,D,N,k)
                cases.append({"q":q,"D":D,"N":N,"matrices_enumerated":total,
                              "nullity_counts":dict(sorted(counts.items()))})
    return {"status":"pass","total_matrices_enumerated":sum(x['matrices_enumerated'] for x in cases),"cases":cases}


def check_reduced_dimensions():
    count=0
    for q in (2,3,4):
        for m in range(1,6):
            for d in range(1,7):
                actual=reduced_homogeneous(m,d,q)
                predicted=predicted_basis(m,d,q)
                assert actual==predicted,(q,m,d)
                if q==2: assert len(actual)==sum(math.comb(m,j) for j in range(1,min(m,d)+1))
                if d<q: assert len(actual)==math.comb(m+d-1,d)
                count += 1
    ranks=[]
    for q,m,d in ((2,3,2),(2,3,3),(2,4,3),(2,4,5),(3,3,2),(3,3,3),(3,3,4),(4,3,3),(4,3,4),(4,3,5)):
        F=Field(q); basis=predicted_basis(m,d,q)
        rows=[[eval_monomial(alpha,x,F) for alpha in basis] for x in product(range(q),repeat=m)]
        rank=rank_field(rows,len(basis),F)
        assert rank==len(basis),(q,m,d,rank,len(basis))
        ranks.append({"q":q,"variables":m,"degree":d,"dimension":len(basis),"evaluation_rank":rank,"all_points":q**m})
    return {"status":"pass","basis_identities_checked":count,"exhaustive_evaluation_ranks":ranks}


def check_trace_polarization():
    rng=random.Random(261128031)
    cases=[]
    for q,d,m,trials in ((2,3,4,20),(3,3,4,20),(4,3,4,30),(4,4,4,15)):
        F=Field(q)
        allmon=[alpha for e in range(d+1) for alpha in compositions(e,m) if max(alpha,default=0)<q]
        n=0
        for _ in range(trials):
            poly={a:rng.randrange(q) for a in allmon}
            for I in combinations(range(m),d):
                alpha=tuple(int(i in I) for i in range(m)); coef=poly[alpha]
                for c in range(1,q):
                    for z in range(q):
                        increments=[]
                        for j,i in enumerate(I):
                            y=[0]*m; y[i]=z if j==0 else 1; increments.append(y)
                        value=0
                        for mask in range(1<<d):
                            x=[0]*m
                            for j in range(d):
                                if mask>>j&1: x=[F.add[a][b] for a,b in zip(x,increments[j])]
                            v=F.trace(F.mul[c][eval_polynomial(poly,x,F)])
                            value=(value+(-1)**(d-mask.bit_count())*v)%F.p
                        expected=F.trace(F.mul[F.mul[c][coef]][z])
                        assert value==expected,(q,d,I,c,z,value,expected)
                        n += 1
        # Nondegeneracy of the trace pairing, including the F4 extension case.
        tables=[tuple(F.trace(F.mul[a][z]) for z in range(q)) for a in range(q)]
        assert len(set(tables))==q
        cases.append({"q":q,"characteristic":F.p,"degree":d,"variables":m,"random_polynomials":trials,
                      "coefficient_recovery_identities":n,"trace_pairing_rank":int(round(math.log(q,F.p)))})
    return {"status":"pass","field4_definition":"F2[t]/(t^2+t+1), elements encoded as a0+2*a1","cases":cases}


def insert_binary(basis,x):
    for b in basis:
        if x & (1 << (b.bit_length()-1)): x ^= b
    if not x: return basis
    pivot=1 << (x.bit_length()-1)
    result=[b ^ x if b & pivot else b for b in basis]
    result.append(x)
    return tuple(sorted(result,reverse=True))


def orthogonal_binary(basis,D):
    piv={b.bit_length()-1:b for b in basis}
    result=()
    for j in range(D):
        if j in piv: continue
        v=1<<j
        for p,b in piv.items():
            if b>>j&1: v |= 1<<p
        for b in basis: assert (b&v).bit_count()%2==0
        result=insert_binary(result,v)
    assert len(result)+len(basis)==D
    return result


def binary_evaluation_rows(m,d):
    mon=[sum(1<<j for j in I) for e in range(1,min(d,m)+1) for I in combinations(range(m),e)]
    rows=[]
    for x in range(1<<m):
        row=0
        for j,mask in enumerate(mon):
            if x & mask == mask: row |= 1<<j
        rows.append(row)
    return rows,len(mon)


def uniform_subspace_point_mass(D,N,rank):
    if rank>N: return Fraction(0)
    numerator=math.prod(2**N-2**j for j in range(rank))
    return Fraction(numerator,2**(D*N))


def check_exact_subspace_dp():
    outputs=[]
    for m,d,u in ((3,2,0),(3,2,2),(3,3,0)):
        rows,D=binary_evaluation_rows(m,d); N=D+u
        counts={():1}
        state_counts=[1]
        for _ in range(N):
            new=Counter()
            for basis,count in counts.items():
                for x in rows: new[insert_binary(basis,x)] += count
            counts=dict(new); state_counts.append(len(counts))
        denom=(2**m)**N
        assert sum(counts.values())==denom
        kernel_counts={orthogonal_binary(b,D):v for b,v in counts.items()}
        assert len(kernel_counts)==len(counts)
        assert sum(kernel_counts.values())==denom
        nullities=Counter()
        present_uniform_mass=Fraction(0); l1_present=Fraction(0)
        for K,count in kernel_counts.items():
            k=len(K); nullities[k] += count
            unif=uniform_subspace_point_mass(D,N,D-k)
            present_uniform_mass += unif
            l1_present += abs(Fraction(count,denom)-unif)
        uniform_total=sum(gaussian(D,r,2)*uniform_subspace_point_mass(D,N,r) for r in range(D+1))
        assert uniform_total==1
        TV=(l1_present+1-present_uniform_mass)/2
        assert 0<=TV<=1
        outputs.append({"q":2,"coefficient_space":"V_{m,d,2}: all nonempty squarefree monomials of degrees 1 through d; no constant monomial",
                        "variables":m,"degree":d,"D":D,"N":N,"ordered_point_sequences":denom,
                        "reachable_kernel_subspaces":len(kernel_counts),"all_subspaces":sum(gaussian(D,r,2) for r in range(D+1)),
                        "DP_state_counts_by_sample":state_counts,"full_subspace_TV_exact":str(TV),"full_subspace_TV":float(TV),
                        "evaluation_nullity_probabilities":{str(k):float(Fraction(v,denom)) for k,v in sorted(nullities.items())},
                        "iid_nullity_probabilities":{str(k):float(nullity_prob(D,N,k,2)) for k in range(D+1)}})
    return {"status":"pass","method":"Exact integer dynamic program over canonical row spaces, then exact orthogonal-complement conversion to kernels. TV includes all missing iid subspaces.",
            "interpretation":"These very small examples are not in the asymptotic regime and need not be close to iid matrices.","cases":outputs}


def binary_rank(rows,D):
    basis=[0]*D; r=0
    for x in rows:
        while x:
            j=x.bit_length()-1
            if basis[j]: x ^= basis[j]
            else:
                basis[j]=x; r += 1; break
    return r


def float_nullity_probs(D,N,q,maxk=6):
    gam=[1.0]
    for i in range(1,max(D,N)+1): gam.append(gam[-1]*(1-q**(-i)))
    u=N-D
    answer={}
    for k in range(max(0,-u),min(D,maxk)+1):
        answer[str(k)]=q**(-k*(k+u))*gam[D]*gam[N]/(gam[k]*gam[k+u]*gam[D-k])
    answer['tail_beyond_reported']=max(0.,1-sum(answer.values()))
    return answer


def wilson_interval(successes,trials):
    z=1.959963984540054
    a=successes/trials
    denominator=1+z*z/trials
    centre=(a+z*z/(2*trials))/denominator
    half=z*math.sqrt(a*(1-a)/trials+z*z/(4*trials*trials))/denominator
    return [max(0.,centre-half),min(1.,centre+half)]


def binary_cubic_evaluator(m):
    """Sparse on-demand evaluations, avoiding a table of 2^m points."""
    mon=[sum(1<<j for j in I) for e in (1,2,3) for I in combinations(range(m),e)]
    flags={mask:1<<j for j,mask in enumerate(mon)}
    def evaluate(x):
        active=[1<<j for j in range(m) if x>>j&1]
        row=0
        for e in (1,2,3):
            for I in combinations(active,e): row |= flags[sum(I)]
        return row
    return evaluate,len(mon)


def monte_carlo():
    rng=random.Random(261128275)
    records=[]
    for m,trials in ((8,160),(12,160),(16,160),(24,40),(28,40)):
        if m<=16:
            rows,D=binary_evaluation_rows(m,3)
            evaluate=rows.__getitem__
        else: evaluate,D=binary_cubic_evaluator(m)
        for u in ((0,2) if m<=16 else (0,)):
            N=D+u; poly=Counter(); iid=Counter(); distinct=Counter(); failures=0
            redundant_count=0
            for _ in range(trials):
                points=[rng.randrange(1<<m) for _ in range(N)]
                failures += binary_rank(points,m)<m
                k=D-binary_rank((evaluate(x) for x in points),D)
                unique_nonzero=len(set(points)-{0})
                assert k>=max(0,D-unique_nonzero)
                redundant_count += N-unique_nonzero
                poly[k] += 1
                iid[D-binary_rank((rng.getrandbits(D) for _ in range(N)),D)] += 1
                if m<=16:
                    sample=rng.sample(range(1,1<<m),N)
                    distinct[D-binary_rank((evaluate(x) for x in sample),D)] += 1
            baseline=float_nullity_probs(D,N,2)
            maxrank_nullity=max(0,-u)
            success={label:{"successes":counts[maxrank_nullity],"trials":trials,
                            "empirical_probability":counts[maxrank_nullity]/trials,
                            "Wilson_95_percent_interval":wilson_interval(counts[maxrank_nullity],trials)}
                     for label,counts in [('independent_point_evaluations',poly),('iid_uniform_matrix',iid)]}
            if m<=16:
                success['distinct_nonzero_point_evaluations']={"successes":distinct[maxrank_nullity],"trials":trials,
                    "empirical_probability":distinct[maxrank_nullity]/trials,
                    "Wilson_95_percent_interval":wilson_interval(distinct[maxrank_nullity],trials)}
            Q=2**m
            records.append({"q":2,"coefficient_space":"V_{m,3,2}: all nonempty squarefree monomials of degrees 1 through 3; no constant monomial",
                            "degree":3,"variables":m,"D":D,"N":N,"u":u,"trials_each_model":trials,
                            "evaluation_nullity_counts":dict(sorted(poly.items())),"iid_nullity_counts":dict(sorted(iid.items())),
                            "distinct_nonzero_evaluation_nullity_counts":dict(sorted(distinct.items())) if m<=16 else None,
                            "iid_exact_finite_nullity_probabilities":baseline,"rank_deficient_original_generators":failures,
                            "expected_duplicate_point_pairs":N*(N-1)/(2*Q),
                            "expected_zero_point_samples":N/Q,
                            "expected_redundant_or_zero_samples":N+(Q-1)*math.expm1(N*math.log1p(-1/Q)),
                            "observed_mean_redundant_or_zero_samples":redundant_count/trials,
                            "maximal_rank_estimates":success})
    return {"status":"illustrative_only","seed":261128275,
            "not_a_theorem_test":"No statistical assertion is made from these finite samples. No asymptotic pass/fail test is imposed. Wilson intervals describe Monte Carlo sampling uncertainty, not asymptotic approximation error.",
            "collision_warning":"Independent point samples can force repeated or zero evaluation rows. At m=8,12,16 this is a substantial finite-size effect. Distinct nonzero samples remove these forced dependencies but are a different finite distribution; their asymptotic equivalence follows because N is polynomial in m while 2^m is exponential.","cases":records}


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--output',default='results.json')
    parser.add_argument('--quick',action='store_true')
    args=parser.parse_args(); start=time.monotonic()
    tests={}
    for name,fn in [('gaussian_mobius',check_gaussian_identity),('uniform_nullity_formula',check_uniform_matrix_formula),
                    ('reduced_homogeneous_dimension',check_reduced_dimensions),('trace_polarization',check_trace_polarization),
                    ('exact_kernel_subspace_DP',check_exact_subspace_dp)]:
        tests[name]=fn(); print(name+': pass',flush=True)
    if not args.quick:
        tests['monte_carlo']=monte_carlo(); print('monte_carlo: complete (illustrative only)',flush=True)
    result={'scope':'Supporting finite checks for fixed-degree polynomial evaluation-kernel universality; not a formal proof.',
            'exact_checks':'all passed','python_dependencies':'standard library only','python_version':sys.version,
            'runtime_seconds':round(time.monotonic()-start,3),'tests':tests}
    Path(args.output).write_text(json.dumps(result,indent=2)+'\n')
    print('Saved '+str(Path(args.output).resolve()),flush=True)

if __name__=='__main__': main()

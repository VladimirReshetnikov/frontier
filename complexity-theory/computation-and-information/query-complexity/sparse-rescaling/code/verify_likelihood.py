#!/usr/bin/env python3
"""Exact finite likelihood checks for periodic F4 noise.

Usage: python3 verify_likelihood.py --out ../evidence/likelihood_checks.json
Noise is (3,3,1,1)/8 on (0,1,omega,1+omega); the trace channel is BSC(1/4).
All probabilities use fractions. Overlap bounds live in Q(sqrt(3)); their
ordering is checked by rational squaring, not floating-point approximations.
The finite experiments test identities and bounds, not the asymptotic proof.
"""
import argparse,itertools,json,math
from fractions import Fraction as F
from pathlib import Path
from f4 import mul,trace,exponents,monomial,BinaryBasis,trace_row

# a+b*sqrt(3), exact operations and exact comparison with a rational.
def quad_mul(x,y):return (x[0]*y[0]+3*x[1]*y[1],x[0]*y[1]+x[1]*y[0])
def quad_nonnegative(x):
    a,b=x
    if b==0:return a>=0
    if a>=0 and b>0:return True
    if a<=0 and b<0:return False
    if b>0:return 3*b*b>=a*a
    return a*a>=3*b*b

def evaluate(coeffs,x):
    y=0
    for j,c in enumerate(coeffs):y^=mul(c,monomial((x,),(j,)))
    return y

def ratio_checks(coeffs):
    checks=0;nu=(3,3,1,1)
    for x in range(4):
        for mask in (1,2):
            shift=mul(mask,evaluate(coeffs,x))
            for z in range(4):
                lhs=F(nu[z^shift],nu[z])
                rhs=F((3,1)[trace(z)^trace(shift)],(3,1)[trace(z)])
                assert lhs==rhs
                checks+=1
    return checks

def pairwise_probability(coeffs,pattern):
    m=len(pattern)
    counts=[];bound=(F(1),F(0))
    for mask in pattern:
        one=sum(trace(mul(mask,evaluate(coeffs,x))) for x in range(4))
        counts.append((4-one,one))
        bound=quad_mul(bound,(F(4-one,4),F(one,8)))
    numerator=0
    for shifts in itertools.product((0,1),repeat=m):
        count=math.prod(counts[i][a] for i,a in enumerate(shifts))
        for noise in itertools.product((0,1),repeat=m):
            truth=math.prod((3,1)[a] for a in noise)
            competitor=math.prod((3,1)[noise[i]^shifts[i]] for i in range(m))
            if competitor>=truth:numerator+=count*truth
    probability=F(numerator,16**m)
    assert quad_nonnegative((bound[0]-probability,bound[1])),(coeffs,pattern,probability,bound)
    return probability,bound

def bayes_success(coeffs_list,queries,theta):
    m=len(queries);words=set()
    for coeffs in coeffs_list:
        word=sum(trace(mul(mask,evaluate(coeffs,x)))<<i for i,(x,mask) in enumerate(queries))
        words.add(word)
    if theta==0:success=F(len(words),len(coeffs_list))
    else:
        assert theta==F(1,4)
        numerator=sum(3**(m-min((y^c).bit_count() for c in words)) for y in range(1<<m))
        success=F(numerator,len(coeffs_list)*4**m)
    return success,len(words)

def optimal_one_variable(d):
    exps=exponents(1,d);basis=BinaryBasis();queries=[]
    for mask in (1,2):
        for x in range(4):
            if basis.add(trace_row((x,),mask,exps)):queries.append((x,mask))
    assert len(queries)==2*(d+1)
    return queries

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--out',type=Path,default=Path(__file__).resolve().parents[1]/'evidence/likelihood_checks.json')
    args=ap.parse_args()
    patterns=[(1,),(2,),(1,1),(2,1),(2,2),(2,1,1),(2,2,1),(2,2,2)]
    pair_checks=ratio_total=0;bayes=[];examples=[]
    for d in (2,3):
        messages=list(itertools.product(range(4),repeat=d+1))
        W=[c for c in messages if all(trace(evaluate(c,x))==0 for x in range(4))]
        assert len(W)==2**(1+2*1 if d==2 else 4)
        for coeffs in messages:
            ratio_total+=ratio_checks(coeffs)
            if not any(coeffs):continue
            for pattern in patterns:
                probability,bound=pairwise_probability(coeffs,pattern);pair_checks+=1
                if coeffs==(1,)+(0,)*d:
                    examples.append(dict(degree=d,difference='constant 1',masks=pattern,defeat_or_tie_probability=str(probability),overlap_bound_rational=str(bound[0]),overlap_bound_sqrt3_coefficient=str(bound[1])))
        designs=[('ordinary_all_points',[(x,1) for x in range(4)]),('optimal_mixed',optimal_one_variable(d)),('both_masks_all_points',[(x,a) for a in (1,2) for x in range(4)])]
        for name,queries in designs:
            for theta in (F(0),F(1,4)):
                success,word_count=bayes_success(messages,queries,theta)
                row=dict(degree=d,design=name,queries=queries,noise_flip_probability=str(theta),message_count=len(messages),distinct_noiseless_outputs=word_count,full_message_success=str(success))
                if name=='ordinary_all_points':
                    # One representative per complete trace word gives the quotient experiment.
                    representatives={}
                    for c in messages:
                        key=tuple(trace(evaluate(c,x)) for x in range(4))
                        representatives.setdefault(key,c)
                    quotient_success,_=bayes_success(list(representatives.values()),queries,theta)
                    assert quotient_success==len(W)*success
                    row['invisible_class_size']=len(W);row['quotient_success']=str(quotient_success)
                    row['exact_quotient_factor_verified']=True
                if name=='optimal_mixed' and theta==0:assert success==1
                bayes.append(row)
    result=dict(field='F4=F2[w]/(w^2+w+1)',noise_weights=[3,3,1,1],noise_denominator=8,ratio_identity_checks=ratio_total,pairwise_overlap_checks=pair_checks,comparison_method='Exact Fractions and rational ordering in Q(sqrt(3))',bayesian_experiments=bayes,invisible_constant_examples=examples)
    args.out.parent.mkdir(parents=True,exist_ok=True);args.out.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(dict(ratio_checks=ratio_total,overlap_checks=pair_checks,bayes_experiments=len(bayes),path=str(args.out)),indent=2))
if __name__=='__main__':main()

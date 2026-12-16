#!/usr/bin/env python3
"""Exact finite checks for polynomial polarization and alternating forms."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
import json
from pathlib import Path
from verify_tensor_exact import add, mul, vectors


def neg(x,q):
    return x if q==4 else (-x)%q


def sub(x,y,q):
    return add(x,neg(y,q),q)


def field_sum(xs,q):
    result=0
    for x in xs: result=add(result,x,q)
    return result


def pow_field(x,k,q):
    result=1
    for _ in range(k): result=mul(result,x,q)
    return result


def monomials(n,d,q):
    return tuple(a for a in product(range(min(d,q-1)+1),repeat=n) if sum(a)<=d)


def monomial_value(a,x,q):
    result=1
    for power,value in zip(a,x): result=mul(result,pow_field(value,power,q),q)
    return result


def derivative(a,x,hs,q):
    result=0
    d=len(hs)
    for choices in product((0,1),repeat=d):
        v=tuple(field_sum([z]+[h[j] for h,yes in zip(hs,choices) if yes],q)
                for j,z in enumerate(x))
        term=monomial_value(a,v,q)
        if (d-sum(choices))%2: term=neg(term,q)
        result=add(result,term,q)
    return result


def matrix_rank(rows,q):
    a=[list(row) for row in rows]
    if not a:return 0
    row=0
    for col in range(len(a[0])):
        pivot=next((j for j in range(row,len(a)) if a[j][col]),None)
        if pivot is None:continue
        a[row],a[pivot]=a[pivot],a[row]
        inv=next(x for x in range(1,q) if mul(x,a[row][col],q)==1)
        a[row]=[mul(inv,x,q) for x in a[row]]
        for j in range(len(a)):
            if j!=row and a[j][col]:
                c=a[j][col]
                a[j]=[sub(x,mul(c,y,q),q) for x,y in zip(a[j],a[row])]
        row+=1
        if row==len(a):break
    return row


def check_polarization(q,n,d):
    mons=monomials(n,d,q)
    vs=vectors(q,n)
    zero=(0,)*n
    basis=tuple(tuple(int(i==j) for i in range(n)) for j in range(n))
    # Full polarization matrix on all basis tuples.
    rows=[]
    for mon in mons:
        rows.append([derivative(mon,zero,hs,q) for hs in product(basis,repeat=d)])
        for coords in combinations(range(n),d):
            hs=tuple(basis[j] for j in coords)
            want=int(mon==tuple(int(j in coords) for j in range(n)))
            assert derivative(mon,zero,hs,q)==want
        # Deterministic set of vector tuples, including nonprime scalars in F4.
        for t in range(6):
            hs=tuple(vs[(t*(j+2)+j+1)%len(vs)] for j in range(d))
            value=derivative(mon,zero,hs,q)
            for x in vs:
                assert derivative(mon,x,hs,q)==value
            v=vs[(7*t+2)%len(vs)]
            changed=(tuple(add(a,b,q) for a,b in zip(hs[0],v)),)+hs[1:]
            assert derivative(mon,zero,changed,q)==add(value,derivative(mon,zero,(v,)+hs[1:],q),q)
            for c in range(q):
                scaled=(tuple(mul(c,a,q) for a in hs[0]),)+hs[1:]
                assert derivative(mon,zero,scaled,q)==mul(c,value,q)
    rank=matrix_rank(rows,q)
    squarefree=len(tuple(combinations(range(n),d)))
    assert rank>=squarefree
    return {"q":q,"n":n,"degree":d,"polynomial_dimension":len(mons),
            "polarization_rank":rank,"squarefree_degree_d_count":squarefree,
            "fiber_dimension":len(mons)-rank,
            "basepoint_independence_and_Fq_linearity":"PASS",
            "squarefree_coefficient_recovery_without_factorial":"PASS"}


def check_rm_distance(q,n,d):
    mons=monomials(n,d,q)
    vs=vectors(q,n)
    values=[[monomial_value(a,x,q) for x in vs] for a in mons]
    minimum=len(vs)
    histogram=Counter()
    for cs in product(range(q),repeat=len(mons)):
        if not any(cs):continue
        weight=sum(field_sum((mul(c,row[j],q) for c,row in zip(cs,values)),q)!=0
                   for j in range(len(vs)))
        minimum=min(minimum,weight)
        histogram[weight]+=1
    a,b=divmod(d,q-1)
    expected=Fraction(q-b,q**(a+1))
    assert Fraction(minimum,len(vs))==expected
    return {"q":q,"n":n,"degree":d,"dimension":len(mons),
            "nonzero_functions_checked":q**len(mons)-1,
            "exact_minimum_relative_weight":str(expected),
            "weight_histogram":dict(sorted(histogram.items()))}


def det3(rows,q):
    a,b,c=rows
    pos=field_sum([mul(mul(a[0],b[1],q),c[2],q),mul(mul(a[1],b[2],q),c[0],q),mul(mul(a[2],b[0],q),c[1],q)],q)
    minus=field_sum([mul(mul(a[2],b[1],q),c[0],q),mul(mul(a[1],b[0],q),c[2],q),mul(mul(a[0],b[2],q),c[1],q)],q)
    return sub(pos,minus,q)


def check_alt3(q,n):
    coords=tuple(combinations(range(n),3))
    vs=vectors(q,n)
    basis=tuple(tuple(int(i==j) for i in range(n)) for j in range(n))
    # Basis contractions for all (x,y). A final uniform z tests a linear functional.
    contractions=[]
    for x,y in product(vs,repeat=2):
        contractions.append([[det3(tuple(tuple(v[j] for j in ids) for v in (x,y,e)),q)
                              for ids in coords] for e in basis])
    histogram=Counter()
    minimum=Fraction(1)
    for cs in product(range(q),repeat=len(coords)):
        if not any(cs):continue
        zero=sum(all(field_sum((mul(c,a,q) for c,a in zip(cs,row)),q)==0 for row in mat)
                 for mat in contractions)
        b=Fraction(zero,len(contractions))
        nonzero_probability=(1-b)*Fraction(q-1,q)
        minimum=min(minimum,nonzero_probability)
        histogram[str(nonzero_probability)]+=1
    expected=Fraction(1)
    for j in range(1,4):expected*=1-Fraction(1,q**j)
    assert minimum==expected
    return {"q":q,"n":n,"order":3,"dimension":len(coords),
            "nonzero_forms_checked":q**len(coords)-1,
            "prefixes_per_form":len(contractions),
            "nonzero_probability_histogram":dict(sorted(histogram.items())),
            "minimum_relative_weight":str(minimum),
            "expected_exterior_cap":str(expected)}


def check_periodic_noise():
    q=4
    periodic=[Fraction(1,2),Fraction(1,2),Fraction(0),Fraction(0)]
    aperiodic=[Fraction(4,5),Fraction(1,5),Fraction(0),Fraction(0)]
    def periods(nu):
        return [a for a in range(q) if all(nu[z]==nu[add(z,a,q)] for z in range(q))]
    assert periods(periodic)==[0,1]
    assert periods(aperiodic)==[0]
    def likelihood(nu,constant,ys):
        ans=Fraction(1)
        for y in ys:ans*=nu[sub(y,constant,q)]
        return ans
    for ys in product(range(q),repeat=3):
        assert likelihood(periodic,0,ys)==likelihood(periodic,1,ys)
    contrast=[likelihood(aperiodic,c,(0,0,0)) for c in (0,1)]
    assert contrast[0]!=contrast[1]
    # A small-characteristic diagnostic: x^2 is nonconstant over F4,
    # but its second additive derivative vanishes identically.
    square_values=[pow_field(x,2,q) for x in range(q)]
    assert len(set(square_values))==4
    for x,h1,h2 in product(range(q),repeat=3):
        assert derivative((2,),(x,),((h1,),(h2,)),q)==0
    assert derivative((1,1),(0,0),((1,0),(0,1)),q)==1
    return {"q":4,"periodic_law":[str(x) for x in periodic],
            "period_group":[0,1],"transcripts_exhausted":4**3,
            "constant_zero_and_one_likelihoods_equal":"PASS",
            "aperiodic_law":[str(x) for x in aperiodic],
            "aperiodic_period_group":[0],
            "aperiodic_likelihoods_at_000":[str(x) for x in contrast],
            "F4_square_values":square_values,
            "F4_second_difference_of_square":"identically zero",
            "F4_cross_term_polarization_at_e1_e2":1}


def main():
    data={"status":"PASS",
          "polarization":[check_polarization(2,4,3),check_polarization(3,3,3),check_polarization(4,3,3)],
          "reed_muller_minimum_distance":[check_rm_distance(2,4,2),check_rm_distance(3,2,2),check_rm_distance(4,2,2)],
          "alternating_three_forms":[check_alt3(q,n) for q in (2,3) for n in (3,4)],
          "periodic_noise_obstruction":check_periodic_noise(),
          "limits":"Finite identities and finite minimum weights only; no global asymptotic proof is delegated to computation."}
    Path(__file__).with_name("polynomial_alternating_validation.json").write_text(json.dumps(data,indent=2)+"\n")
    print(json.dumps(data,indent=2))


if __name__=="__main__":main()

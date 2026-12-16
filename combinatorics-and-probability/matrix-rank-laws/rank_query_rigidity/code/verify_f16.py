#!/usr/bin/env python3
"""Exact F16 rank laws, fixed/adaptive probes, and a three-query discriminator.

All arithmetic and comparisons are exact. Only the Python standard library is
used. The two ensembles are a0*x + a1*x^2 and x^4 + a0*x + a1*x^2, with
(a0, a1) uniform in F16^2. Inputs and replies use the polynomial basis
1, t, t^2, t^3 of F2[t]/(t^4+t+1).
"""
from collections import Counter
from fractions import Fraction
from itertools import product
import json

# F16 = F2[t]/(t^4+t+1); bit i is the coefficient of t^i.
def mul(a,b):
    out=0
    while b:
        if b&1: out^=a
        b>>=1
        a<<=1
        if a&16: a^=0b10011
    return out

def square(a): return mul(a,a)

for a in range(1,16):
    assert {mul(a,b) for b in range(1,16)}==set(range(1,16))

def inv(a):
    assert a != 0
    return next(b for b in range(1,16) if mul(a,b)==1)

def dot(row,vector):
    out=0
    for a,b in zip(row,vector): out^=mul(a,b)
    return out

def matrix_inverse(matrix):
    """Gauss-Jordan elimination over F16, including an exact inverse check."""
    n=len(matrix)
    aug=[list(row)+[int(i==j) for j in range(n)]
         for i,row in enumerate(matrix)]
    for col in range(n):
        pivot=next(i for i in range(col,n) if aug[i][col])
        aug[col],aug[pivot]=aug[pivot],aug[col]
        scale=inv(aug[col][col])
        aug[col]=[mul(scale,x) for x in aug[col]]
        for i in range(n):
            if i==col: continue
            scale=aug[i][col]
            aug[i]=[x^mul(scale,y) for x,y in zip(aug[i],aug[col])]
    inverse=[row[n:] for row in aug]
    assert [row[:n] for row in aug]==[[int(i==j) for j in range(n)]
                                    for i in range(n)]
    for i in range(n):
        for j in range(n):
            assert dot(matrix[i],[inverse[t][j] for t in range(n)])==int(i==j)
    return inverse

def apply(a0,a1,x,monic=False):
    y=mul(a0,x)^mul(a1,square(x))
    return y^square(square(x)) if monic else y

def nullity(a0,a1,monic=False):
    count=sum(apply(a0,a1,x,monic)==0 for x in range(16))
    assert count in (1,2,4,8,16)
    return count.bit_length()-1

def adaptive_transcript(evaluate):
    """The second input depends on the low bit of the first reply."""
    first_reply=evaluate(1)
    second_input=3 if first_reply&1 else 2
    return (1,first_reply,second_input,evaluate(second_input))

# The inputs 1,2,4 are independent over F2. The evaluation matrix sends
# (a0,a1,a2) to the three replies for a0*x+a1*x^2+a2*x^4.
three_inputs=(1,2,4)
assert len({(1 if mask&1 else 0)^(2 if mask&2 else 0)^
            (4 if mask&4 else 0) for mask in range(8)})==8
moore=[[x,square(x),square(square(x))] for x in three_inputs]
moore_inverse=matrix_inverse(moore)

def recover_coefficients(replies):
    return tuple(dot(row,replies) for row in moore_inverse)

hist=[]
checks=0
adaptive_laws=[]
leading_counts=[]
discriminator_checks=0
for monic in (False,True):
    counts=Counter(nullity(a0,a1,monic) for a0 in range(16) for a1 in range(16))
    hist.append([counts[j] for j in range(5)])
    # In characteristic two any two distinct nonzero elements are F2-independent.
    for x in range(1,16):
        for y in range(1,16):
            if x==y: continue
            pairs=Counter((apply(a0,a1,x,monic),apply(a0,a1,y,monic))
                          for a0 in range(16) for a1 in range(16))
            assert len(pairs)==256 and set(pairs.values())=={1}
            checks+=1
    adaptive=Counter()
    leading=Counter()
    for a0,a1 in product(range(16),repeat=2):
        evaluate=lambda x: apply(a0,a1,x,monic)
        adaptive[adaptive_transcript(evaluate)]+=1
        replies=tuple(evaluate(x) for x in three_inputs)
        recovered=recover_coefficients(replies)
        assert recovered==(a0,a1,int(monic))
        leading[recovered[2]]+=1
        # The decision rule is: leading coefficient 0 -> linear code;
        # leading coefficient 1 -> monic coset.
        assert bool(recovered[2])==monic
        discriminator_checks+=1
    assert len(adaptive)==256 and set(adaptive.values())=={1}
    assert leading==Counter({int(monic):256})
    adaptive_laws.append(adaptive)
    leading_counts.append(dict(sorted(leading.items())))

assert adaptive_laws[0]==adaptive_laws[1]

# Direct comparison with all 2^16 equally likely binary 4x4 matrices.
# The tuple gives the images of basis elements 1,2,4,8.
iid_adaptive=Counter()
for columns in product(range(16),repeat=4):
    def evaluate_iid(x):
        out=0
        for i,column in enumerate(columns):
            if x&(1<<i): out^=column
        return out
    iid_adaptive[adaptive_transcript(evaluate_iid)]+=1
assert len(iid_adaptive)==256 and set(iid_adaptive.values())=={256}
assert iid_adaptive==Counter({key:256*count
                             for key,count in adaptive_laws[0].items()})

assert hist==[[30,225,0,0,1],[86,135,35,0,0]]
distance=sum(abs(a-b) for a,b in zip(*hist))/512
print(json.dumps({'status':'all exhaustive checks passed','field_modulus':'t^4+t+1',
  'coefficients_per_ensemble':256,'independent_ordered_query_pairs_checked':checks,
  'independent_ordered_query_pairs_per_ensemble':210,
  'nullity_counts_linear_code':hist[0],'nullity_counts_monic_coset':hist[1],
  'rank_law_TV_exact':str(Fraction(sum(abs(a-b) for a,b in zip(*hist)),512)),
  'rank_law_TV':distance,
  'adaptive_two_query_experiment':{
      'first_input':1,
      'second_input_rule':'2 if the first reply has low bit 0, otherwise 3',
      'distinct_transcripts_per_ensemble':256,
      'multiplicity_per_transcript_per_ensemble':1,
      'ensemble_transcript_laws_equal':True,
      'iid_binary_matrices_enumerated':16**4,
      'iid_distinct_transcripts':256,
      'iid_multiplicity_per_transcript':256,
      'both_ensemble_transcript_laws_equal_iid':True},
  'perfect_three_query_discriminator':{
      'inputs':list(three_inputs),
      'moore_matrix':moore,
      'verified_moore_inverse':moore_inverse,
      'coefficient_order':['x','x^2','x^4'],
      'maps_checked':discriminator_checks,
      'correct_classifications':discriminator_checks,
      'recovered_leading_coefficient_counts_linear_code':leading_counts[0],
      'recovered_leading_coefficient_counts_monic_coset':leading_counts[1],
      'error_probability_exact':'0'}},indent=2))

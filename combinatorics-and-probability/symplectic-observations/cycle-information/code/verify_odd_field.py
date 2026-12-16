#!/usr/bin/env python3
"""Independent exact verification of the arbitrary-graph Fourier identity.

Uses direct vector enumeration over odd prime fields, then compares EVERY
Fourier coefficient with the principal-submatrix rank formula. Standard
library only; all comparisons are rational or integer equalities.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
import json

def rank(a, q):
    a = [row[:] for row in a]
    r = 0
    for j in range(len(a)):
        p = next((i for i in range(r,len(a)) if a[i][j] % q), None)
        if p is None:
            continue
        a[r],a[p] = a[p],a[r]
        inv = pow(a[r][j], -1, q)
        a[r] = [x*inv % q for x in a[r]]
        for i in range(len(a)):
            if i != r:
                b = a[i][j]
                a[i] = [(x-b*y) % q for x,y in zip(a[i],a[r])]
        r += 1
    return r

def matrix(vertices, edges, t, q):
    a = [[0]*len(vertices) for _ in vertices]
    pos = {v:i for i,v in enumerate(vertices)}
    for (u,v),c in zip(edges,t):
        if u in pos and v in pos:
            a[pos[u]][pos[v]]=c
            a[pos[v]][pos[u]]=-c % q
    return a

def verify(q, vertices, edges):
    N=q*q
    xs=[x for x in product(range(q),repeat=2) if x != (0,0)]
    counts=Counter()
    for assignment in product(xs,repeat=vertices):
        label=tuple((assignment[u][0]*assignment[v][1]
                     -assignment[u][1]*assignment[v][0])%q for u,v in edges)
        counts[label]+=1
    denom=(N-1)**vertices
    coefficient_checks=0
    rank_two_nonstars=0
    for t in product(range(q),repeat=len(edges)):
        phase=[0]*q
        for label,c in counts.items():
            phase[sum(x*y for x,y in zip(t,label))%q]+=c
        assert len(set(phase[1:])) == 1
        actual=Fraction(phase[0]-phase[1],denom)
        total=0
        for mask in range(1<<vertices):
            active=[i for i in range(vertices) if mask>>i&1]
            rk=rank(matrix(active,edges,t,q),q)
            assert rk%2 == 0
            total+=(-1)**(vertices-len(active))*N**(len(active)-rk//2)
        assert actual == Fraction(total,denom), (q,t,actual,total)
        coefficient_checks+=1
        support=[edge for edge,c in zip(edges,t) if c]
        is_star=any(all(v in edge for edge in support) for v in range(vertices))
        if rank(matrix(list(range(vertices)),edges,t,q),q)==2 and not is_star:
            rank_two_nonstars+=1
    if len(edges)==vertices*(vertices-1)//2:
        expected=((q**vertices-1)*(q**vertices-q)//(q*(q*q-1))
                  -vertices*(q**(vertices-1)-1)
                  +vertices*(vertices-1)//2*(q-1))
        assert rank_two_nonstars==expected
    return {'q':q,'vertices':vertices,'edges':edges,
            'vector_assignments':denom,'all_fourier_coefficients_checked':coefficient_checks,
            'rank_two_nonstar_count':rank_two_nonstars,'passed':True}

def main():
    examples=[(3,3,list(combinations(range(3),2))),
              (3,4,list(combinations(range(4),2))),
              (5,3,list(combinations(range(3),2)))]
    results=[verify(*example) for example in examples]
    out=Path(__file__).resolve().parents[1]/'verification/odd_field_checks.json'
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps(results,indent=2)+'\n')
    print(json.dumps(results,indent=2))

if __name__=='__main__':
    main()

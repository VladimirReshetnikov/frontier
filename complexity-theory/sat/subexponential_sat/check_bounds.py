#!/usr/bin/env python3
"""Rational upper bounds and the affine-plane certificate. Python 3.10+."""
if not __debug__:
    raise RuntimeError("Run the finite checks with assertions enabled.")

from fractions import Fraction as F
from itertools import permutations, combinations
from math import isqrt, comb

def root(a):
    """Outward square-root bound with absolute error <= 10^-18."""
    d = 10**18
    return F(isqrt((a.numerator*d*d)//a.denominator)+1,d)

def log_upper(n):
    return F((n**8192 - 1).bit_length(),8192)

def row(g,flags):
    # path bound on equalities, and two old widths per rectangle
    a = (1+2*(g-1))*(g-1)
    b = (1+F(g-1,2))*comb(g-1,2)
    return root((a+b*(F(4,9) if flags else 1))/comb(g*g,2))

def check_poly():
    values=[]
    for m in range(5,10):
        g=2**m
        total=root(F(4*g+10,9*g))
        for i in range(4):
            total += root(F(2**(i+1)))*row(g**(2**i),True)
        # for i >= 4, row(G^(2^i)) <= 2/G^(2^(i-1)), ratio < 1/2
        total += 4*root(F(32))/g**8
        values.append(root(F(2*(m+1)))*total)
        print('streamed',m, 'upper',float(values[-1]))
    caps = [300101,294684,297221,304010,313075]
    assert all(v < F(u,100000) for v,u in zip(values,caps))
    assert max(values)<F(3131,1000)
    return max(values)

edges=tuple(combinations(range(9),2))
plans=[[(0,1,2),(3,4,5),(6,7,8)],
       [(0,3,6),(1,4,7),(2,5,8)],
       [(0,5,7),(1,3,8),(2,4,6)],
       [(0,4,8),(2,3,7),(1,5,6)]]
def supports(plan):
    assert sorted(sum(plan,()))==list(range(9))
    operations=[plan]
    for a,b,c in plan:
        for x,y in [((b,),(c,)),((a,),(b,c))]:
            operations.append((x,y,tuple(sorted(set(range(9))-set(x+y)))))
    for op in operations:
        label={v:i for i,block in enumerate(op) for v in block}
        for coeffs in sorted(set(permutations((4,4,0)))|set(permutations((4,3,2)))):
            yield tuple(0 if label[x]==label[y] else coeffs[3-label[x]-label[y]] for x,y in edges)

def certificate():
    S=[list(supports(plan)) for plan in plans]
    assert all(len(L)==63 for L in S)
    M=[max(sum(x*x+y*y+6*x*y for x,y in zip(v,w)) for v in A for w in B)
       for A,B in combinations(S,2)]
    assert M == [1494]*6
    B=F(sum(M),3*4**2*4**2)
    print('affine pair maxima',M,'squared norm',B,'with slack',float(B*F(100001,100000)**2))
    assert B*F(100001,100000)**2 < F(289,1000)*F(81,2)
    return B

def check_cached():
    certificate()
    values=[]
    for g in range(13,169):
        pairs=comb(g,2)
        sizes=[g//9+(i<g%9) for i in range(9)]
        scale=root(2*log_upper(g+1))
        row_cost=root(F(2))*row(g,False)+root(F(2,g))
        make=root(1-F(comb(g-max(sizes),2),pairs))
        merge=root(F(289,1000)*F(81,2)*F(sum((x*y)**2 for x,y in combinations(sizes,2)),pairs**2))
        values.append((row_cost*scale,make*scale,merge*scale))
    for i,label in enumerate(['row','build','merge']):
        val,g=max((v[i],g) for g,v in enumerate(values,13))
        assert g == (13,163,168)[i]
        assert val < F((1986502,1799995,1962613)[i],1000000)
        print('cached',label, 'upper',float(val),'at',g)
    a=max(max(z) for z in values)
    assert a<F(1987,1000)
    return a

if __name__=='__main__':
    p=check_poly()
    c=check_cached()
    for ratio,stream_cap,table_cap in [(F(1),3131,1987),(F(12,11),3270,2075),(F(10),9901,6282)]:
        assert p*root(ratio) < F(stream_cap,1000)
        assert c*root(ratio) < F(table_cap,1000)
        print('loss squared',ratio,'upper',float(p*root(ratio)),float(c*root(ratio)))
    assert 2*p<F(6262,1000) and 2*c<F(3974,1000)
    assert F(754,100)*F(1987,1000) < F(1499,100)
    print("All coefficient bounds passed.")

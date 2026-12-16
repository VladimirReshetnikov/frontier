#!/usr/bin/env python3
"""Exact checks of the three-part formula, plus high-precision block examples.

No numerical computation of the full asymptotic spectrum is assumed. This
tests the partition side of the theorem and the optimization in the paper.
"""
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from itertools import combinations, product
from random import Random


def check(ok):
    if not ok:
        raise AssertionError("verification failed")


def psi(weights):
    x, y, z = sorted(weights, reverse=True)
    return x+y+(F(max(0, (x+y)*z-x*y)**2, 4*x*y*z) if z else F(0))


def three_parts(n, edges, a=0, b=1):
    """Each edge is a pair (bitset of vertices, integer weight)."""
    full = (1 << n)-1
    W = sum(w for e,w in edges)
    cuts = {S:sum(w for e,w in edges if S&e and e&~S)
            for S in range(full) if S>>a & 1 and not (S>>b & 1)}
    M = max(cuts.values())
    good = [S for S in cuts if cuts[S]==M]
    if not W:
        return 0
    gap = min((M-v for v in cuts.values() if v<M), default=W)
    lam = F(gap, 16*n*W)
    L0 = max(8*4096*n*W/lam**3, 256**2*W/lam**4)
    L = (L0.numerator+L0.denominator-1)//L0.denominator
    expected = F(L+M)
    for S in good:
        for U in good:
            if S & ~U:
                continue
            C, R = U ^ S, full ^ U
            for Y in range(1 << n):
                if not Y & ~C:
                    check(cuts[S|Y] == M)
            P = H = K = 0
            for e,w in edges:
                if S&e and R&e:
                    if C&e:
                        K += w
                    else:
                        P += w
                elif C&e:
                    check(bin(C&e).count("1")==1)
                    check((S|R)&e)
                    if S&e:
                        H += w
            for i in range(n):
                if C & (1<<i):
                    check(sum(w for e,w in edges if e>>i&1 and e&S and not e&R) ==
                          sum(w for e,w in edges if e>>i&1 and e&R and not e&S))
            check(M==P+H+K)
            expected = max(expected,L+M+F(H*H,4*(L+P)))
    best = F(0)
    # Compare independently with all labelled partitions, including those
    # that do not arise from an optimal pair or have coalesced anchors.
    for rest in product(range(3), repeat=n-1):
        labels = (0,)+rest
        totals = [0]*8
        for e,w in edges+[((1<<a)|(1<<b),L)]:
            parts = 0
            for j in range(n):
                if e>>j&1:
                    parts |= 1 << labels[j]
            totals[parts] += w
        best = max(best, totals[7]+psi([totals[3],totals[5],totals[6]]))
    check(best==expected)
    return int(best>L+M)


def check_hypergraphs():
    edges=[e for e in range(1,16) if bin(e).count("1")>=2]
    positive = 0
    for mask in range(1,1<<len(edges)):
        positive += three_parts(4,[(e,1) for i,e in enumerate(edges) if mask>>i&1])
    print("All 2047 nonempty four-vertex simple hypergraphs passed.",
          positive, "strict corrections.")
    g=Random(808)
    positive=0
    for n in [5,6,7]:
        for _ in range(40):
            edges = [(e,g.randint(1,4)) for e in range(1,1<<n)
                     if bin(e).count("1")>=2 and g.random()<0.22]
            positive += three_parts(n,edges or [(3,1)])
    print("120 weighted examples passed.", positive, "strict corrections.")


def block_score(L, mult):
    """Degrees are powers of 2. m[j] is multiplicity of degree 2**j."""
    ln2 = D(2).ln()
    def moments(t):
        weights = [m*(ln2*j*(2+t-t*t)).exp() for j,m in enumerate(mult)]
        return sum(weights),sum(j*w for j,w in enumerate(weights))
    lo,hi = D(0),D("0.5")
    for _ in range(146):
        t=(lo+hi)/2
        mass,first = moments(t)
        if first*(1-2*t)>2*L*t*mass:
            lo=t
        else:
            hi=t
    mass,_=moments((hi+lo)/2)
    return mass.ln()/ln2 - L*((lo+hi)/2)**2


def check_degrees():
    with localcontext() as ctx:
        ctx.prec=64
        target = D(2).ln()/16
        for L in map(D,[100,1000,10000,100000,1000000]):
            a=block_score(L,[16,8,1])
            b=block_score(L,[32,0,2])
            check(b>a)
            scaled = (b-a)*L*L
            print("L =",L,"  scaled difference =",format(scaled,'.12f'))
        check(abs(scaled-target)<D('0.0000003'))
        print("Block comparison passed.  Limit =",format(target,'.12f'))


def tangent_check():
    def tr(X):
        return [list(row) for row in zip(*X)]
    def mul(A,B):
        return [[sum(a*b for a,b in zip(row,col)) for col in tr(B)] for row in A]
    def add(A,B,sgn=1):
        return [[a+sgn*b for a,b in zip(r,s)] for r,s in zip(A,B)]
    def inv(A):
        n=len(A)
        aug=[list(r)+[F(i==j) for j in range(n)] for i,r in enumerate(A)]
        for j in range(n):
            k=next(i for i in range(j,n) if aug[i][j])
            aug[j],aug[k]=aug[k],aug[j]
            aug[j]=[a/aug[j][j] for a in aug[j]]
            for i in range(n):
                if i!=j:
                    aug[i]=[a-aug[i][j]*b for a,b in zip(aug[i],aug[j])]
        return [r[n:] for r in aug]
    g=Random(13)
    for n in range(2,10):
        I=[[F(i==j) for j in range(n)] for i in range(n)]
        X=[[F(g.randint(-99,99),2**(5*n)) for j in range(n)] for i in range(n)]
        S=add(X,tr(X),-1)
        P=inv(add(I,S))
        M=mul(add(I,S,-1),P)
        check(mul(tr(M),M)==I)
        for i,j in combinations(range(n),2):
            Y=[[F(0)]*n for _ in range(n)]
            Y[i][j]=1
            Y[j][i]=-1
            Z=mul(M,Y)
            # S' = -(I+S) M' (I+M)^(-1)
            dS=mul(mul(add(I,S),Z),inv(add(I,M)))
            dS=[[-x for x in row] for row in dS]
            check(add(dS,tr(dS))==[[0]*n for _ in range(n)])
            dM=mul(mul(add(I,M),dS),P)
            check(add(Z,dM)==[[0]*n for _ in range(n)])
    print("120 skew directions passed exact rational Cayley differentiation.")


if __name__=="__main__":
    check_hypergraphs()
    check_degrees()
    tangent_check()

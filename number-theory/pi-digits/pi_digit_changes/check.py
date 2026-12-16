#!/usr/bin/env python3
"""Finite checks for Digit changes and prediction in the expansions of pi.

Run with Python 3.10 or later, without -O. No third-party packages needed.
These checks are not a formal verification of the paper.
"""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, lcm, prod


def rank(vectors):
    """Rank over F_2, vectors packed in little-endian integers."""
    basis = {}
    for x in vectors:
        while x:
            h = x.bit_length()
            if h not in basis:
                basis[h] = x
                break
            x ^= basis[h]
    return len(basis)


def ordered_bases():
    tested = 0
    tight = 0
    for m in range(2, 7):
        for v in product(range(8), repeat=m):
            k = rank(v)
            if k == 0 or any(rank(v[:j] + v[j+1:]) < k for j in range(m)):
                continue
            p = [rank(v[:j]) for j in range(m+1)]
            s = [rank(v[j:]) for j in range(m+1)]
            low = [i for i in range(m) if p[i] < p[i+1]]
            high = [i for i in range(m) if s[i] > s[i+1]]
            assert rank(v[i] for i in high) == k == rank(v[i] for i in low)
            gaps = [p[j]+s[j]-k for j in range(1,m)]
            assert sum(high)-sum(low) == sum(gaps) >= k
            assert all(gaps[i] > 0 for i in low)
            tested += 1
            tight += sum(gaps) == k
    print("Ordered bases over F_2 in dimension 3, lengths 2 through 6")
    print(f"  {tested} nonzero-rank lists without coloops, {tight} tight cases")


# Polynomials in t have coefficient lists in ascending order.
def mul(a, b):
    c = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i+j] += x*y
    return c


def power(a, n):
    x = [1]
    for _ in range(n):
        x = mul(x, a)
    return x


def scaled_rows():
    """Test the polynomial identities in the cleared row construction.
    Here the expansion can instead be tested on real integer centers:
    a polynomial identity in the center parameters, with no division by them.
    """
    n = (2, 4)
    base = 6
    Q = (base**2*5, base**4*7)
    G = ([0,F(1),F(-1,2),F(1,3)], [0,F(1),F(-1,2),F(1,3),F(-1,4)])
    cap = (3,2)
    D = prod(lcm(*range(1,len(g)))**a for g,a in zip(G,cap))
    trials = 0
    for centers in [(0,0),(7,-11),(18,54)]:
        for lam in product(*[range(j+1) for j in cap]):
            for beta in product(*[range(j+1) for j in lam]):
                # Direct coefficient of u^beta in the scaled polynomial.
                P = [D]
                for i in (0,1):
                    f = [Q[i]*x for x in G[i]]
                    f[0] = centers[i]
                    P = mul(P, power(f,lam[i]-beta[i]))
                    P = [x*comb(lam[i],beta[i]) for x in P]
                # Collect the expansion labelled by a, then multiply by (1+t)^h.
                R = [0]*len(P)
                for a in product(*[range(j,k+1) for j,k in zip(beta,lam)]):
                    label = prod(comb(l,u)*c**(l-u) for l,u,c in zip(lam,a,centers))
                    den = prod(y**(u-v) for y,u,v in zip(Q,a,beta))
                    min_power = sum(t*(u-v) for t,u,v in zip(n,a,beta))
                    assert den % base**min_power == 0
                    T = [D*prod(comb(u,v) for u,v in zip(a,beta))]
                    for i in (0,1):
                        T = mul(T, power(G[i],a[i]-beta[i]))
                    assert all(x.denominator == 1 for x in T)
                    for j,x in enumerate(T):
                        R[j] += den*label*x
                for h in (0,1,3):
                    direct = mul(P,power([1,1],h))
                    by_label = [sum(comb(h,k)*R[s-k] for k in range(h+1)
                                    if 0<=s-k<len(R)) for s in range(len(direct))]
                    assert direct == by_label
                    assert all(q.denominator == 1 for q in direct)
                    trials += len(direct)
    print(f"Scaled row expansion and base-power factors: {trials} coefficients")


def margin():
    # The universal lower bound follows by replacing eps by 1/8
    # in each adverse term of g/eps^2, and using A<=1.
    d = F(1,8)
    lower = (1-d)/4-(2+d)/32-(2+d)/512-F(1,512)
    assert lower > F(1,8)
    print("Parameter margin, all 0 < eps <= 1/8")
    print(f"  g/eps^2 >= {lower} > 1/8")
    for n in range(8,4097):
        u = F(1,n)
        x = 1-u/2
        theta = x*x
        A = x-u*u/32
        B = x-u*u/64
        eta = u*u/512
        assert theta < A < B < x < 1
        g = (1+u)*(A*(1-eta)-theta)-(1+eta-A*(1-eta))
        assert g == u*u*(1-u)/4 - (2+u)*u*u/32 - (2+u)*A*eta - eta
        assert g >= lower*u*u
    print("  exact margin identity passed for eps = 1/8, ..., 1/4096")


def atan_interval(m, terms):
    a = sum(F((-1)**k, (2*k+1)*m**(2*k+1)) for k in range(terms))
    b = a + F((-1)**terms, (2*terms+1)*m**(2*terms+1))
    return min(a,b), max(a,b)


def bbp():
    # Machin's identity and alternating-series enclosures, independently of BBP.
    a,b = atan_interval(5,130)
    c,d = atan_interval(239,45)
    lo,hi = 16*a-4*d,16*b-4*c
    f = F(0)
    for n in range(81):
        R = F(4,8*n+1)-F(2,8*n+4)-F(1,8*n+5)-F(1,8*n+6)
        f = 16*f+R
        bound = F(23,960*(n+1)**2)
        assert -bound < 16**n*lo-f <= 16**n*hi-f < bound
    print("BBP tail at n = 0, ..., 80: passed against Machin intervals")


def sampling():
    # Directly check the normalized coefficient identity for fourth roots
    # by working in Z[i] via exact integer pairs.
    count = 0
    for M in range(2,7):
        for exps in product(range(4), repeat=M):
            co = [(1,0)]+[(0,0)]*M
            for x in exps:
                for k in range(M,0,-1):
                    a,b = co[k-1]
                    c,d = ((a,b),(-b,a),(-a,-b),(b,-a))[x]
                    co[k] = (co[k][0]+c,co[k][1]+d)
            for k in range(1,M):
                bins = [0]*4
                for sub in combinations(exps,k):
                    bins[sum(sub)%4] += 1
                assert sum(bins)==comb(M,k)
                assert co[k]==(bins[0]-bins[2],bins[1]-bins[3])
                count += 1
    print(f"Subset Fourier identity: {count} exact checks with fourth roots of unity")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so assertions are active")
    ordered_bases()
    scaled_rows()
    margin()
    bbp()
    sampling()
    print("All finite checks passed.")


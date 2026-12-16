"""Exact finite checks of four calculations in the physics reading guide."""
from fractions import Fraction as Q
from math import isqrt
from itertools import combinations
from collections import Counter


def code():
    p = (1009,1409,1721,1453,1657,1373,1201,1049,1033,1873,1601,1933,1493,
         1301,1621,1489,1061)
    assert len(set(p)) == len(p) == 17
    for prime in p:
        assert prime%4 == 1 and all(prime%d for d in range(2,isqrt(prime)+1))
    rows = [sum(1<<j for j,y in enumerate(p) if pow(y,(x-1)//2,x)==x-1) for x in p]
    assert all(((rows[i]>>j)^(rows[j]>>i))%2 == 0 for i,j in combinations(range(17),2))
    # Count output supports of all nonidentity graph stabilizers.
    mask = (1<<15)-1
    weight = Counter()
    for v in range(1,1<<17):
        av = sum(((v&r).bit_count()%2)<<j for j,r in enumerate(rows))
        weight[((av|v)&mask).bit_count()] += 1
        if v==1<<4:
            assert (av|v)==sum(1<<(j-1) for j in (5,9,11,13,16,17))
    assert min(weight)==4 and weight[4]==16
    print("Prime graph: all 131071 words, minimum output support 4, multiplicity 16")


def mixer(h,r):
    # Signs of Sylvester matrices indexed by binary words.
    m = h-r
    s = [[(-1)**((i&j).bit_count()) for j in range(h)] for i in range(h)]
    d = [row[r:] for row in s[r:]]
    e = [[sum(s[i][x]*s[y][x]*s[y][j] for x in range(r) for y in range(r))
          for j in range(r,h)] for i in range(r,h)]
    assert all(abs(z)==r for row in e for z in row)
    # Verify (D-lambda E)(D-lambda E)^t=h I modulo
    # mr lambda^2 + 2r lambda - 1. No floating point arithmetic.
    def dot(x,y):
        return sum(a*b for a,b in zip(x,y))
    for i in range(m):
        for j in range(i+1):
            a = dot(d[i],d[j])
            b = dot(d[i],e[j])+dot(e[i],d[j])
            c = dot(e[i],e[j])
            assert m*r*a+c==m*r*h*(i==j)
            assert m*b+2*c==0
    v = [x*y for u,w in zip(d,e) for x,y in zip(u,w)]
    assert sum(v)==-m*r*r
    assert sum((x+Q(r*r,m))**2 for x in v)==r*r*(m*m-r*r)


def coding():
    # Lower approximations at an increasing finite list of stages.
    # Approximation errors used in the proof include both endpoints.
    for q in (Q(1,2),Q(2,3),Q(9,10)):
        for shift in (Q(-1,4),Q(0),Q(1,4)):
            total = Q(0)
            for n in range(1,121):
                target = Q(n//5,1+n//5)
                r = (target-total)/q**(n+1) + shift
                c = max(0,(r-Q(1,4))//1)
                total += c*q**(n+1)
                assert 0 <= target-total <= 2*q**(n+1)
    print("Boundary trace: 1080 exact rounding and partial sum tests")


def grid():
    # Check stabilized upper grid records at dyadic and non-dyadic targets.
    for target in (Q(5,4),Q(1,3),Q(7,2)):
        for k in range(1,11):
            emitted = set()
            for stage in range(k,24):
                a = target*(1-Q(1,2**stage))
                emitted.add(Q(-(-a*2**k//1),2**k))
            assert target <= max(emitted) < target+Q(1,2**k)
    print("Hagedorn endpoints: 30 finite grid checks")


if __name__=="__main__":
    code()
    for h in (4,8,16,32,64):
        for r in (1,2):
            if h-r>2:
                mixer(h,r)
    print("Hadamard truncations: 9 exact Gram and variance checks")
    coding()
    grid()

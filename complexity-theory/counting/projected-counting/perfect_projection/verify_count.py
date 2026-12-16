"""Test every refinement matrix for all nonempty sets of widths 1 and 2.
Group consecutive fair-bit tickets that execute identical continuation tests.
"""
from fractions import Fraction as F
from itertools import product
from random import Random
from sampler import Cell,FiniteOracle,apply
from counter import CounterByDecisions,inverse_gate
from verify import laws

def test_refine():
    trees = windows = 0
    worst = F(1)
    for n in (1,2):
        den = 1 << (3*n)
        for mask in range(1,1 << (1<<n)):
            s = [x for x in range(1<<n) if mask>>x & 1]
            k = len(s)
            alg = CounterByDecisions(n,FiniteOracle(s, decision=True).ask)
            moment = 0
            for a in product(range(1<<n),repeat=2*n):
                rows = a + tuple(1 << i for i in range(n))
                ys = [len({apply(rows[:h],x) for x in s}) for h in range(3*n+1)]
                assert ys[-1]==k
                thresholds = [den//inverse_gate(h,ys[h]) for h in range(3*n)]
                assert thresholds==sorted(thresholds,reverse=True)
                # Cover the possible low-bit tickets by all dyadic thresholds.
                mean = 0
                cuts = sorted({0,den}.union(den >> h for h in range(1,3*n+1)))
                for lo,hi in zip(cuts,cuts[1:]):
                    z = alg.refine(Cell(),a,lo)
                    predicted = 1+sum((ys[h+1]-ys[h])*(den//thresholds[h])
                                      for h in range(3*n) if lo<thresholds[h])
                    assert z==predicted
                    mean += (hi-lo)*z
                    moment += (hi-lo)*z*z
                    windows += 1
                assert mean == den*k
                trees += 1
            ratio = F(moment,den*(1 << (2*n*n))*k*k)
            assert ratio<=18
            worst = max(worst,ratio)
    print("Refinement checks:",trees,"trees,",windows,"ticket intervals")
    print("Largest E[Z^2]/k^2 on this domain:",worst)

def median_cdf(z):
    return 10*z**3-15*z**4+6*z**5

def test_median():
    checked = 0
    for n in (1,2,3):
        for mask in range(1,1 << (1<<n)):
            s = tuple(x for x in range(1<<n) if mask>>x & 1)
            prev = inv = square = F(0)
            for j,e,_,_ in laws(n,s):
                cdf = median_cdf(e if j < n+2 else F(1))
                mu = F(len(s),1 << j)
                assert cdf >= prev
                inv += (cdf-prev)/mu
                square += (cdf-prev)*mu**2
                prev = cdf
            assert prev==1 and inv <= 110 and square <= 161
            checked += 1
    print("Median depth moment checks:",checked,"sets")
    for s in ([],[1],[1,2,4,8],list(range(16))):
        alg=CounterByDecisions(4,FiniteOracle(s,decision=True).ask,rng=Random(7143))
        est = alg.estimate(200)
        assert est>=0 and (s or est==0)
        print("Fixed-seed illustration, actual =",len(s),"estimate =",est)

if __name__=="__main__":
    test_refine()
    test_median()
    print("All count checks passed.")


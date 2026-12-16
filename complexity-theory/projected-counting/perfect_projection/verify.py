"""Exact rational checks plus independent regression tests. Python 3.10+."""
from fractions import Fraction as F
from collections import Counter
from itertools import product
from functools import cache
from random import Random
from sampler import Cell, Sampler, FiniteOracle, apply

@cache
def split(n, s, anchor):
    """Partition by one random linear row and either random target or H(anchor)."""
    out = Counter()
    for a in range(1 << n):
        for b in ((0, 1) if anchor is None else ((anchor & a).bit_count() & 1,)):
            out[tuple(x for x in s if (x & a).bit_count() & 1 == b)] += 1
    return out

def step(n, dist, anchor=None):
    result = Counter()
    for s, weight in dist.items():
        for state, mult in split(n, s, anchor).items():
            result[state] += weight*mult
    return result

def laws(n, s):
    """Two independent computations. Propagate target buckets and, separately,
    anchor buckets. Later proposals stop at the first singleton or empty cell."""
    d = n+2
    ordinary, anchored = [Counter({s:1})], {x:[Counter({s:1})] for x in s}
    for _ in range(d):
        ordinary.append(step(n,ordinary[-1]))
        for x in s:
            anchored[x].append(step(n,anchored[x][-1],x))
    e = [F(r[()],r.total()) for r in ordinary]
    assert e[0] == 0
    A = (len(s)-1).bit_length()
    good = 0
    for j in range(1,d+1):
        mass = (e[j] if j < d else 1)-e[j-1]
        assert mass >= 0
        if A <= j <= A+2:
            m = min(j+1,d)
            assert F(1,16) < F(len(s),1 << m) <= F(1,2)
            good += mass
    assert good >= F(3,8)
    for m in range(d+1):
        mu = F(len(s),1 << m)
        assert 1-mu <= e[m] <= 1/(1+mu)
        # Direct path accumulation. Remove dead and singleton states each step.
        cur = ordinary[m].copy()
        proposal = {x:F(0) for x in s}
        for j in range(m,d+1):
            cur.pop((),None)
            for x in s:
                proposal[x] += F(cur.pop((x,),0), 1 << ((n+1)*j))
            if j < d:
                cur = step(n,cur)
        assert sum(proposal.values()) <= 1
        # Independent anchor experiment mixes depths with geometric weights.
        p = {}
        for x in s:
            p[x] = sum(F(anchored[x][j][(x,)],1 << (n*j+j-m+int(j<d)))
                       for j in range(m,d+1))
            assert 0 < p[x] <= 1 and p[x]*8 >= e[m]
            assert proposal[x] == p[x]/(1 << m)
            a = e[m]/32
            q = a/(p[x]+a)
            assert q <= F(1,5)
            assert e[m]*proposal[x]*q/(1-q) == e[m]**2/(32 << m)
        if F(1,16) < mu <= F(1,2):
            assert mu*e[m]**2/32 >= F(1,2048)
        yield m,e[m],proposal,p

def all_laws():
    sets = scales = points = 0
    for n in range(1,4):
        for mask in range(1, 1 << (1 << n)):
            s = tuple(x for x in range(1 << n) if (mask >> x) & 1)
            sets += 1
            for m,e,y,p in laws(n,s):
                scales += 1
                points += len(s)
                if n==3 and s==(0,1,2,3,4) and m==2:
                    print("Example S =",s,"m =",m,"e =",e)
                    for x in s:
                        print("x =",x,"proposal =",y[x],"p =",p[x],
                              "accept =",e/(32*p[x]),"final =",e*y[x]*e/(32*p[x]))
    print("Exact checks:",sets,"nonempty sets,",scales,"set-scale pairs,",points,"point identities")

def harmonic():
    count = 0
    for k in range(11):
        r = F(k,40)
        q = r/(1+r)
        for i in range(7):
            c, cn = 2-F(1,2**i), 2-F(1,2**(i+1))
            s, sn, B = r*c, r*cn, 32 << i
            down = q/(q+(1-q)/c)
            assert down <= F(1,3)
            for h in (1,2,3,B//2,B-1):
                assert s**h == down*s**(h-1)+(1-down)*s**(h+1)
                count += 1
            assert s**B == (c/cn)**B * sn**B
            assert (c/cn)**B < F(1,2000)
    print("Harmonic checks:",count,"interior identities and 77 boundary identities")

def decisions():
    n = 3
    s = (0,1,2,3,4)
    oracle = FiniteOracle(s,decision=True)
    alg = Sampler(n,oracle.ask,decision=True)
    for k in range(n+1):
        for rows in product(range(1 << n), repeat=k):
            for b in range(1 << k):
                x = alg.witness(rows,b)
                assert (x in s and apply(rows,x)==b if x is not None
                        else all(apply(rows,z)!=b for z in s))
    print("Decision witness checks: all 4369 systems with up to 3 binary rows on the example")

def fallback():
    # Compare the actual finite fallback's rational thresholds against laws().
    class Check:
        def __init__(self,prob):
            self.prob = prob
        def randrange(self,d):
            x = d*self.prob
            assert x.denominator == 1
            return int(x) - 1 if x else 0
    count = 0
    for n,s in [(1,(0,)),(2,(0,1,2)),(2,(0,1,2,3))]:
        o = FiniteOracle(s)
        alg = Sampler(n,o.ask)
        for m,e,_,p in laws(n,s):
            for x in s:
                i = 7
                alg.rng = Check((2-F(1,1<<i))*e/(32*p[x]))
                assert alg.residual(m,x,i,1) == bool(e)
                count += 1
    print("Exhaustive fallback checks:",count,"rational thresholds")

def test_code():
    rng = Random(77717)
    for mode in (False,True):
        for s,t in [((),1),((1,),4),((0,1),9),((0,1,2,3,4),5),((0,2,4,6),2)]:
            oracle = FiniteOracle(s,largest=True,decision=mode)
            alg = Sampler(3,oracle.ask,decision=mode,rng=rng)
            out = alg.sample(t)
            assert (out is None if not s else len(out)==t and set(out)<=set(s))
    # Replay complete single draws from the actual sampler on a skewed projection.
    pairs = [(x,y) for x in range(5) for y in range(1 << x)]
    s = {x for x,y in pairs}
    oracle = FiniteOracle(s)
    alg = Sampler(3,oracle.ask,rng=rng)
    draws = Counter(alg.sample()[0] for _ in range(500))
    assert set(draws) == s
    print("Fixed-seed illustration only. Hidden multiplicities: 1, 2, 4, 8, 16.")
    print("500 single draws:",[draws[i] for i in range(5)],"queries:",oracle.calls)

if __name__ == "__main__":
    all_laws()
    harmonic()
    decisions()
    fallback()
    test_code()
    print("All checks passed.")


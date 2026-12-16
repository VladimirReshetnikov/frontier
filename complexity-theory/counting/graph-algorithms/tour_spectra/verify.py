"""Deterministic finite checks for the paper. Run with python3 verify.py."""
from itertools import permutations, combinations
from random import Random
from collections import Counter
from math import comb
from tour_lab import (Ring, unrank, tours, firsts, pieces, hosts, modular_model,
                      basis_family, routing_family, signed_terms, recover,
                      recover_coefficients)


def complete(n):
    return [(x, y) for x in range(n) for y in range(n) if x != y]


def histogram(n, G):
    return Counter(v for _, v in tours(n, G))


def check():
    rng = Random(228041)
    ranks = 0
    for m in range(13):
        for k in range(m+1):
            for i, S in enumerate(combinations(range(m), k)):
                assert unrank(m,k,i) == S
                ranks += 1
            assert unrank(m,k,comb(m,k)) is None
    print(f"Subset codes: {ranks} valid ranks and all first invalid ranks passed.")
    # All loopless digraphs on four vertices. The weights depend on the mask.
    n = 4
    arcs = complete(n)
    tests, signed = 0, 0
    for mask in range(1 << len(arcs)):
        G = {e: ((j*j+3*mask+j) % 7)-3 for j,e in enumerate(arcs) if mask >> j & 1}
        q = 2+mask%4
        wanted = firsts(n, G, q)
        F = pieces(n, G, 2, q)
        for tour in wanted.values():
            assert all(S in F for S in combinations(tour, 2))
        covered = {}
        for H in hosts(F, 2):
            for a,T in firsts(n,{e:G[e] for e in H},q).items():
                covered[a] = min(covered.get(a,T),T)
        assert covered == wanted
        tests += 1
        if mask % 19 == 0 or mask == (1 << len(arcs))-1:
            answer = Counter()
            for sign,costs in signed_terms(n,G,[[0,2],[1,3]]):
                answer[sum(costs)] += sign
            assert answer == histogram(n,G)
            signed += 1
    print(f"Canonical residues: all {tests} loopless labelled digraphs on 4 vertices passed.")
    print(f"Signed network: {signed} of those graphs passed coefficient by coefficient.")

    comparisons = 0
    for n in (4,5,6,7):
        A = complete(n)
        for _ in range(65):
            G = {e:rng.randrange(-7,9) for e in A if rng.random() < .8}
            r = rng.randrange(2,min(n,5)+1)
            X = tuple(sorted(rng.sample(range(n),r)))
            Y = tuple(sorted(rng.sample(range(n),r)))
            q = rng.choice([1,2,3,4,9])
            R = routing_family(X,Y,G,q)
            F = basis_family(X,Y,G,q)
            assert R <= F and len(F) <= q*(1 << (2*r-1))
            comparisons += 1
    print(f"All-routings versus prefix basis: {comparisons} seeded cases passed.")

    # A denser example where the theoretical upper bound on d is deliberately
    # replaced by the valid data-dependent ceiling |F|^(1/r).
    n,r = 6,5
    A = complete(n)
    G = {e:(7*i*i+3*i+1)%13 for i,e in enumerate(A)}
    F = pieces(n,G,r,1,basis=False,weighted=True)
    Hs = hosts(F,r)
    best = min((c,T) for T,c in tours(n,G))
    assert any(set(best[1]) <= set(H) for H in Hs)
    assert all(len(H)<len(G) for H in Hs)
    print("Strict thinning: n=6, r=5, weighted, "
          f"{len(F)} pieces, {len(Hs)} distinct hosts, largest has "
          f"{max(map(len,Hs))}/{len(G)} arcs, optimum retained.")

    for n in [4,5]:
        G = {e:rng.randrange(3) for e in complete(n)}
        B = [[u for u in range(n) if u%3 == i] for i in range(3)]
        h = histogram(n, G)
        terms = list(signed_terms(n,G,B))
        assert any(s < 0 for s,c in terms)
        ans = recover_coefficients(terms,2*n,12)
        assert ans == [h[i] for i in range(2*n+1)]
        print(f"Full signed transform: n={n}, {len(terms)} terms, coefficients {ans}.")
    num = 0
    for d in range(1,7):
        for P in (1,2,7,13):
            R = Ring(d,P)
            roots = list(R.roots())
            assert len(set(roots)) == R.N
            for k in range(R.N):
                words = [R.power(w,k) for w in roots]
                v = tuple(sum(x) % R.m for x in zip(*words))
                assert v == ((R.N % R.m if k == 0 else 0),)+(0,)*(d-1)
                num += 1
            for _ in range(4):
                factors = [tuple(rng.randrange(R.m) for _ in range(d)) for i in range(3)]
                v = R.one
                for a in factors:
                    v = R.mul(v,a)
                assert R.scalar_hub(factors) == v[0]
    print(f"Lifted root orthogonality: {num} identities, plus 96 scalar hub tests passed.")

    # Full certificate on a tiny input through the host enumerator. Larger
    # tests isolate the prime argument by substituting a direct modular oracle.
    G = {(0,1):0,(1,2):0,(2,0):-1,(0,2):9,(2,1):0,(1,0):0}
    result,p,t = recover(3,G,lambda q:modular_model(3,G,q,2))
    assert set(result) == {-1,9}
    print(f"Certificate via hosts: totals {sorted(result)}, separating prime {p}, cap {t}.")
    for z in range(25):
        n = 5
        G = {e:rng.choice([0,0,0,1,-1])*(10**12+39) for e in complete(n)
             if rng.random() < .75}
        ground = list(tours(n,G))
        def direct(q):
            return {w % q: T for T,w in ground}
        result,p,t = recover(n,G,direct)
        assert set(result) == {w for T,w in ground}
        assert len({w%p for w in result}) == len(result)
        assert len(result) <= t <= max(1,2*len(result))
    print("Long signed weights: 25 additional prime certificates passed via direct oracle.")
    print("PASS. These checks use exhaustive evaluation, not the fast contraction engines.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required. Remove -O.")
    check()


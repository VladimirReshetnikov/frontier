"""Exhaustive and seeded finite checks. Run using Python 3.10+ with -B."""
from itertools import combinations, product
from random import Random
from math import comb
from collections import Counter, defaultdict
from sketch import dot, invert, run

rng = Random(20261213)


def bits(n):
    return range(1 << n)


def indices(x):
    while x:
        v = x & -x
        yield v
        x -= v


def anti(fam):
    return tuple(sorted(x for x in set(fam) if not any(
        y != x and x & y == y for y in fam)))


def hits(x, fam):
    return all(x & e for e in fam)


def leaves(fam, banned=0):
    """Use 2-petal flowers to stress the two branches in tiny instances."""
    fam = anti(fam)
    for a,b in combinations(sorted(fam,key=int.bit_count),2):
        if a.bit_count() != b.bit_count() or not a & b:
            continue
        c = a & b
        rest = tuple(x for x in fam if x not in (a,b))
        yield from leaves(rest+(c,),banned)
        yield from leaves(rest+(a ^ c,b ^ c),banned|c)
        return
    yield fam,banned


def verify_dummies():
    leaves_seen = total = 0
    for _ in range(150):
        n = rng.randrange(1,6)
        clauses = []
        for _ in range(rng.randrange(1,9)):
            scope = rng.sample(range(n),rng.randrange(1,min(n,3)+1))
            e = sum(1 << (2*j+rng.randrange(2)) for j in scope)
            clauses.append(e)
        tagged = [e | (1 << (2*n+i)) for i,e in enumerate(clauses)]
        literal_mask = (1 << (2*n))-1
        for leaf,banned in leaves(tagged):
            assert not banned & ~literal_mask
            leaves_seen += 1
            assert all((e & ~literal_mask).bit_count()<=1 for e in leaf)
        for assignment in bits(n):
            true = sum(1 << (2*j+((assignment >> j)&1)) for j in range(n))
            missed = sum(not (e & true) for e in clauses)
            costs = []
            for leaf,banned in leaves(tagged):
                if true & banned:
                    continue
                if hits(true, [e for e in leaf if e <= literal_mask]):
                    costs.append(sum(not e & true for e in leaf if e > literal_mask))
            assert costs == [missed], (clauses,assignment,costs)
            total += 1
    print(f"Marked clauses: {leaves_seen} leaf visits, {total} assignments, exact and disjoint")


def decoder(fam, n, filt, selectors):
    ans = 0
    for j,e in enumerate(fam):
        visible = e & filt
        if visible.bit_count()==1 and selectors[j] & visible:
            ans ^= visible
    return ans


def small_support():
    # All subfamilies of the 10 triples and exhaustive choices of S.
    triples = [v for v in bits(5) if v.bit_count()==3]
    total = 0
    for mask in bits(10):
        fam = [v for i,v in enumerate(triples) if mask>>i&1]
        for S in bits(5):
            if not hits(S,fam):
                continue
            if any(hits(S^v,fam) for v in indices(S)):
                continue
            # The private-pair prescription. Let each unconstrained
            # filter coordinate be 1, and choose one selector per element.
            avoid = 0
            z = [0]*len(fam)
            for v in indices(S):
                j = next(j for j,e in enumerate(fam) if e & S == v)
                avoid |= fam[j]^v
                z[j] |= v
            assert not S & avoid
            assert decoder(fam,5,31 ^ avoid,z) == S
            total += 1
    print(f"Private witnesses: {total} minimal solutions from 1024 triple families")


def codebook():
    # Two blocks use the same rows of one matrix, with independent inputs.
    def full(rows):
        return len({tuple(dot(row,z) for row in rows) for z in bits(4)}) == 2**len(rows)
    systems = [([0b00011, 0b11000],[0b00110,0b10000]),
               ([0b00101, 0b01010],[0b11000,0b00011])]
    checked = 0
    for A in product(bits(4),repeat=5):
        checked += 1
        def project(s):
            v = 0
            for i in range(5):
                if (s >> i)&1:
                    v ^= A[i]
            return v
        if all(full(list(map(project,sys))) for pair in systems for sys in pair):
            print(f"Shared linear map: rank tests passed after {checked} matrices, rows {A}")
            return
    raise AssertionError("no common matrix")


def expansion(polys, j, precision):
    """Sum of a binomial moment by selecting nonempty sets of monomials.
    Scope bit 0 denotes variable 0. Mask 0 encodes the constant monomial.
    """
    out = 0
    for chosen in combinations(polys,j):
        pools = []
        for poly in chosen:
            terms = []
            for m in range(1,1<<len(poly)):
                x = 0
                for i,t in enumerate(poly):
                    if m>>i&1:
                        x |= t
                terms.append((x,m.bit_count()-1))
            pools.append(terms)
        for term in product(*pools):
            support = 0
            extra = 0
            for mask, e in term:
                support |= mask
                extra += e
            if extra < precision:
                out += (-2)**extra * (1 << (5-support.bit_count()))
    return out % (1<<precision)


def test_expansion():
    for _ in range(110):
        ps = [[rng.randrange(32) for _ in range(rng.randrange(5))]
              for _ in range(rng.randrange(1,6))]
        vals = [sum(sum(x&m==m for m in p)%2 for p in ps) for x in bits(5)]
        for j in range(min(4,len(ps)+1)):
            for P in [2,6]:
                assert expansion(ps,j,P)==sum(comb(v,j) for v in vals) % (1<<P)
    print("Parity expansion: 110 systems, including repetitions, empty sums and constants")


def tiny_solver():
    # Use an explicit generator for a path on three vertices with edges ab,bc.
    # a,b,c filters are independent and one mask bit distinguishes the two
    # incidences of b. The two minimum-by-inclusion sets are a+c and b.
    fam = [3,6]
    pools = [decoder(fam,3,t&7,[3,4+2*(t>>3)]) for t in bits(4)]
    failed = [sum((not e&v)<<j for j,e in enumerate(fam)) for v in pools]
    hist, _ = run(pools,3,1,4)
    assert hist == [pools.count(0),sum(y.bit_count()==1 for y in pools)]
    values = [v.bit_count() for v,w in zip(pools,failed) if w==0 and v.bit_count()<=2]
    assert set(v for v,w in zip(pools,failed) if w==0) == {2,5}
    assert invert(values,2) == [values.count(i) for i in range(3)]
    print("Path a-b-c: feasible code counts by size",invert(values,2),
          "and distinct set counts [0, 1, 1]")


if __name__ == "__main__":
    verify_dummies()
    small_support()
    codebook()
    test_expansion()
    tiny_solver()


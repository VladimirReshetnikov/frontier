#!/usr/bin/env python3
"""Exact finite examples and reproducible Monte Carlo for Boolean evaluation codes.

Usage: python3 check_rm.py > checks.txt

"With replacement" takes n independent uniform points in F_2^k. "Distinct"
takes a uniformly random n-element subset. Both use the same evaluation
matrix. The theorem concerns an asymptotic sequence; the finite differences
visible in these checks include the effect of repeated points.
"""
import argparse
import itertools
import math
import random
from collections import Counter
from fractions import Fraction


def evaluation(k, r):
    """Return D and a fast independent evaluator using coordinate-mask intersections."""
    monomials = [s for h in range(1, r + 1) for s in itertools.combinations(range(k), h)]
    d = len(monomials)
    all_terms = (1 << d) - 1
    kill = [0] * k
    for j, mon in enumerate(monomials):
        for i in mon:
            kill[i] |= 1 << j
    tables = []
    for start in range(0, k, 8):
        width = min(8, k - start)
        tab = [all_terms] * (1 << width)
        # Index is the mask of absent variables within the current block.
        for u in range(1, len(tab)):
            bit = u & -u
            tab[u] = tab[u ^ bit] & ~kill[start + bit.bit_length() - 1]
        tables.append(tab)
    def row(x):
        missing = ((1 << k) - 1) ^ x
        v = all_terms
        for tab in tables:
            v &= tab[missing & (len(tab) - 1)]
            missing >>= 8
        return v
    return d, row


def rank(rows, d):
    """Blocked binary elimination. Each block stores all its generated pivots."""
    bits = 6
    mask = (1 << bits) - 1
    pivots = [{0: 0} for _ in range((d + bits - 1)//bits)]
    rk = 0
    for x in rows:
        while x:
            b = (x.bit_length() - 1)//bits
            u = (x >> (b*bits)) & mask
            block = pivots[b]
            if u in block:
                x ^= block[u]
            else:
                block.update({a ^ u: y ^ x for a, y in block.items()})
                rk += 1
                break
    return rk


def canonical_add(basis, row):
    """Unique reduced echelon tuple for the row space after adding one row."""
    for v in basis:
        if row & (1 << (v.bit_length() - 1)):
            row ^= v
    if row == 0:
        return basis
    pivot = 1 << (row.bit_length() - 1)
    retained = [v ^ row if (v & pivot) else v for v in basis]
    return tuple(sorted(retained + [row], reverse=True))


def onto(n, t):
    # Number of onto functions from n ordered positions to t named symbols.
    return sum((-1)**i * math.comb(t, i) * (t-i)**n for i in range(t+1))


def exact(k, r, u):
    d, row = evaluation(k, r)
    n = d + u
    alph = 1 << k
    basis_by_subset = [()] * (1 << alph)
    mass = Counter()
    ways = [onto(n, t) for t in range(alph+1)]
    for a in range(1, 1 << alph):
        bit = a & -a
        basis = canonical_add(basis_by_subset[a ^ bit], row(bit.bit_length()-1))
        basis_by_subset[a] = basis
        if ways[a.bit_count()]:
            mass[basis] += ways[a.bit_count()]
    total = alph**n
    if sum(mass.values()) != total:
        raise ArithmeticError("support counting discrepancy")
    # Haar matrix: probability of a specified row space U of dimension j is
    # (# surjective maps F_2^n -> U) / 2^(nD); orthogonal complementation
    # bijects row spaces with all labeled kernels.
    haar = {j: Fraction(math.prod(2**n-2**i for i in range(j)), 2**(n*d))
            for j in range(min(d,n)+1)}
    tv = 1 - sum(min(Fraction(count, total), haar[len(U)]) for U, count in mass.items())
    full = Fraction(sum(count for U,count in mass.items() if len(U)==d), total)
    print(f'k={k} r={r} n={n} D={d}  full={full} ({float(full):.8f})')
    print(f'  exact labeled-kernel TV = {tv} ({float(tv):.8f})')
    if r == 1 and tv:
        raise ArithmeticError("degree-one evaluation should be Haar")
    # Independent full enumeration of all ordered samples when feasible.
    if alph**n <= 300000:
        duplicate = Counter()
        for samples in itertools.product(range(alph), repeat=n):
            basis = ()
            for x in samples:
                basis = canonical_add(basis, row(x))
            duplicate[basis] += 1
        if duplicate != mass:
            raise ArithmeticError("ordered sample enumeration disagrees")


def simulate(k, r, u, trials, seed):
    nvars, row = evaluation(k, r)
    n = nvars + u
    rng = random.Random(seed)
    freqs = {}
    for distinct in (False, True):
        hist = Counter()
        for _ in range(trials):
            values = (rng.sample(range(1 << k), n) if distinct else
                      (rng.getrandbits(k) for _ in range(n)))
            deficiency = nvars - rank(map(row, values), nvars)
            hist[deficiency] += 1
        freqs[distinct] = hist
    fmt = lambda hist: ','.join(f'{j}:{c}' for j,c in sorted(hist.items()))
    haar_full = (math.prod(1-2.0**(i-n) for i in range(nvars)) if n>=nvars else 0.)
    print(f'k={k} r={r} n={n} D={nvars} trials={trials} seed={seed} Haar full={haar_full:.8f}')
    print('  iid      '+fmt(freqs[False]))
    print('  distinct '+fmt(freqs[True]))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--quick', action='store_true', help='use four trials per Monte Carlo row')
    args = parser.parse_args()
    print("Exact sample counts (ordered, with replacement)")
    for spec in ((2,1,0),(3,2,0),(3,3,0),(4,3,0),(4,3,2)):
        exact(*spec)
    # Check blocked rank against elementary RREF on independent bit vectors.
    rng = random.Random(911)
    for _ in range(500):
        d = rng.randrange(1, 61)
        rows = [rng.getrandbits(d) for _ in range(rng.randrange(1, 81))]
        space = ()
        for v in rows:
            space = canonical_add(space, v)
        if rank(rows, d) != len(space):
            raise ArithmeticError("rank engines disagree")
    print("Monte Carlo counts by deficiency D-rank (j:count)")
    for k,r,u,trials in ((6,3,0,192),(10,3,0,192),(16,3,0,96),
                         (21,3,0,48),(25,3,0,32),(25,3,2,32)):
        simulate(k,r,u,4 if args.quick else trials, 20261128 + k*100+r*10+u)
    print("PASS")

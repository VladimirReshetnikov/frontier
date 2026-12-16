#!/usr/bin/env python3
"""Seeded Monte Carlo for binary cubic Schur powers at N = D; standard library."""

from collections import Counter
from itertools import combinations
from math import comb, exp, log1p, prod, sqrt
from random import Random


SEED = 20261128
TRIALS = 256
SIZES = (10, 14, 18, 22)


def evaluation_tables(k):
    """Table for each 8-bit block: allowable squarefree monomials of degrees 1,2,3."""
    terms = [sum(1 << j for j in t) for d in (1, 2, 3)
             for t in combinations(range(k), d)]
    dim = len(terms)
    blocked = [sum(1 << i for i, t in enumerate(terms) if (t >> j) & 1)
               for j in range(k)]
    tables = []
    for start in range(0, k, 8):
        size = min(8, k - start)
        table = []
        for pattern in range(1 << size):
            allowed = (1 << dim) - 1
            for j in range(size):
                if not ((pattern >> j) & 1):
                    allowed &= ~blocked[start+j]
            table.append(allowed)
        tables.append(table)
    for x in [0, 1, (1 << k)-1, (1 << k)//3]:
        direct = sum(1 << i for i,t in enumerate(terms) if (x & t) == t)
        assert encode(x,tables) == direct
    return tables


def encode(x, tables):
    value = -1
    for table in tables:
        value &= table[x & 255]
        x >>= 8
    return value


def rank(columns, d):
    """Incremental elimination over GF(2), one Python integer per column."""
    pivots = [0]*(d+1)
    result = 0
    for v in columns:
        while v:
            i = v.bit_length()
            if pivots[i]:
                v ^= pivots[i]
            else:
                pivots[i] = v
                result += 1
                break
    return result


def wilson(hits, n):
    z = 1.959963984540054
    p = hits/n
    den = 1 + z*z/n
    centre = (p+z*z/(2*n))/den
    radius = z*sqrt((p*(1-p)+z*z/(4*n))/n)/den
    return max(0,centre-radius),min(1,centre+radius)


def run(k):
    d = k + comb(k,2) + comb(k,3)
    tables = evaluation_tables(k)
    rng = Random(SEED + k)
    hist = Counter()
    eligible = 0
    memo = {}
    for _ in range(TRIALS):
        samples = [rng.getrandbits(k) for _ in range(d)]
        distinct = set(samples)
        distinct.discard(0)
        eligible += len(distinct) == d
        vectors = []
        for x in distinct:
            if x not in memo:
                memo[x] = encode(x,tables)
            vectors.append(memo[x])
        hist[d-rank(vectors,d)] += 1
    hits = hist[0]
    lo,hi = wilson(hits,TRIALS)
    p_eligible = exp(sum(log1p(-j/(1 << k)) for j in range(1,d+1)))
    print(f"k={k:2}, D=N={d:4}, trials={TRIALS}, seed={SEED+k}")
    print(f"  full rank: {hits}/{TRIALS} = {hits/TRIALS:.4f}; 95% Wilson interval [{lo:.4f}, {hi:.4f}]")
    print(f"  all columns nonzero and distinct: {eligible}/{TRIALS}; exact probability {p_eligible:.6g}")
    print("  deficiency counts: " + ", ".join(f"{j}:{v}" for j,v in sorted(hist.items()) if v))


if __name__ == "__main__":
    print("BINARY CUBICS: MONTE CARLO AT THE CRITICAL LENGTH")
    print("Original generator entries are iid uniform; an input column is a uniform k-bit vector.")
    print("A degree-3 Schur power evaluates all nonconstant squarefree monomials of degree <=3.")
    print("The limiting full-rank probability is %.9f." % prod(1-2.0**(-j) for j in range(1,60)))
    print("A zero or repeated column forces deficiency at N=D. The exact probability of avoiding")
    print("these obstructions is the product of (1-j/2^k), j=1,...,D. Intervals quantify")
    print("Monte Carlo sampling error for each finite k; the theorem concerns the k->infinity limit.")
    print()
    for size in SIZES:
        run(size)

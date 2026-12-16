#!/usr/bin/env python3
"""Independent exact checks of the abelian Euler-factor saturation theorem.

Uses local value histograms (integer arithmetic), not numerical Fourier tests.
The exhaustive tests check all packet pairs in the listed finite groups and
packet sizes. They support the proof; they do not replace the general proof.
Requires Python >=3.10 and NumPy. Run from this directory.
"""
from __future__ import annotations

import itertools as it
import json
import math
from pathlib import Path
from fractions import Fraction
import numpy as np


def group(moduli):
    return list(it.product(*(range(n) for n in moduli)))


def prime_factors(n):
    out = []
    p = 2
    while p * p <= n:
        if n % p == 0:
            a = 0
            while n % p == 0:
                n //= p
                a += 1
            out.append((p, a))
        p += 1
    if n > 1:
        out.append((n, 1))
    return out


def parameters(moduli):
    primary = {}
    for n in moduli:
        for p, a in prime_factors(n):
            primary.setdefault(p, []).append(a)
    L = math.prod(p ** min(aa) for p, aa in primary.items())
    N = math.prod(moduli)
    s = len(primary)
    phi = math.prod(p ** (min(aa) - 1) * (p - 1)
                    for p, aa in primary.items())
    return dict(N=N, L=L, M=N // L, s=s, phi_L=phi,
                k0=2 ** (s - 1) * (N // L),
                delta=str(Fraction(phi, N)))


def evaluation_table(moduli):
    X = group(moduli)
    E = math.lcm(*moduli)
    return X, E, np.array([
        [sum(xi * vi * (E // n) for xi, vi, n in zip(x, v, moduli)) % E
         for v in X] for x in X], dtype=np.int64)


def exhaustive(moduli, k):
    X, E, table = evaluation_table(moduli)
    packets = np.array(list(it.combinations_with_replacement(range(len(X)), k)),
                       dtype=np.int64)
    base = k + 1
    assert base ** E < 2 ** 63
    weights = np.array([base ** a for a in range(E)], dtype=np.int64)
    # Counts in base k+1 cannot carry. Equality is precisely histogram equality.
    signatures = weights[table[packets]].sum(axis=1)
    n = len(packets)
    best = len(X) + 1
    minimizers = 0
    example = None
    for lo in range(0, n, 96):
        hi = min(n, lo + 96)
        dist = np.count_nonzero(signatures[lo:hi, None, :] != signatures[None, :, :],
                                axis=2)
        valid = np.arange(n)[None, :] > np.arange(lo, hi)[:, None]
        values = dist[valid]
        if not len(values):
            continue
        here = int(values.min())
        if here < best:
            best = here
            minimizers = 0
            where = np.argwhere(valid & (dist == best))[0]
            i, j = lo + int(where[0]), int(where[1])
            example = [[list(X[int(a)]) for a in packets[idx]] for idx in (i, j)]
        if here == best:
            minimizers += int(np.count_nonzero(valid & (dist == best)))
    pars = parameters(moduli)
    assert best >= pars['phi_L']
    assert (best == pars['phi_L']) == (k >= pars['k0'])
    return dict(moduli=list(moduli), k=k, packets=n,
                pairs=n * (n - 1) // 2, minimum_disagreement_count=best,
                minimum_density=str(Fraction(best, len(X))),
                minimizer_pairs=minimizers, example=example, predicted=pars)


def disagreement_for_signed(moduli, c):
    X, E, table = evaluation_table(moduli)
    vals = np.array([c.get(x, 0) for x in X], dtype=np.int64)
    assert vals.sum() == 0 and np.count_nonzero(vals)
    D = []
    for vi, v in enumerate(X):
        hist = [0] * E
        for xi, a in enumerate(vals):
            hist[int(table[xi, vi])] += int(a)
        if any(hist):
            D.append(v)
    return len(D), int(np.abs(vals).sum() // 2)


def mixed_constructions():
    # A rank-two primary component for each of 2,3,5.
    # Quotient coordinates (0,2,4), kernel coordinates (1,3,5).
    moduli = (2, 2, 3, 3, 5, 5)
    c = {}
    for x in group(moduli):
        q = (x[0], x[2], x[4])
        if all(a in (0, 1) for a in q):
            c[x] = (-1) ** sum(q)
    d, m = disagreement_for_signed(moduli, c)
    pars = parameters(moduli)
    assert (d, m) == (pars['phi_L'], pars['k0'])
    cube = dict(moduli=moduli, disagreement_count=d, mass=m, predicted=pars)

    # The first non-box saturated configuration: six-cycle on 3 x 5,
    # tensored with a two-point difference on C_2, then lifted over the kernel.
    cycle = {(0, 0): 1, (1, 1): 1, (2, 2): 1,
             (0, 1): -1, (1, 2): -1, (2, 0): -1}
    c = {x: (1 if x[0] == 0 else -1) * cycle.get((x[2], x[4]), 0)
         for x in group(moduli)}
    c = {x: a for x, a in c.items() if a}
    d2, m2 = disagreement_for_signed(moduli, c)
    assert d2 == pars['phi_L'] and 2 * m2 == 3 * pars['k0']
    six_cycle = dict(moduli=moduli, disagreement_count=d2, mass=m2,
                     mass_ratio=str(Fraction(m2, pars['k0'])))
    return [cube, six_cycle]


def main():
    specs = [((2, 2), 2), ((2, 3), 2), ((3, 3), 3),
             ((2, 4), 4), ((2, 2, 3), 4), ((4, 4), 4)]
    results = [exhaustive(moduli, k) for moduli, K in specs for k in range(1, K + 1)]
    out = dict(method='Exact integer value histograms; all unordered distinct packet pairs',
               exhaustive=results, constructions=mixed_constructions(),
               totals=dict(instances=len(results), pairs=sum(r['pairs'] for r in results)))
    target = Path(__file__).with_name('exact_histogram_results.json')
    target.write_text(json.dumps(out, indent=2) + '\n')
    for r in results:
        print(f"X={r['moduli']}, k={r['k']}: min={r['minimum_density']}; "
              f"pairs={r['pairs']:,}")
    print('ALL EXACT CHECKS PASSED:', out['totals'])


if __name__ == '__main__':
    main()

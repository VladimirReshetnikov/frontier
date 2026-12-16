#!/usr/bin/env python3
"""Independent determinant audit of all first-prime exceptions."""
from collections import Counter
from math import comb, isqrt
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
P, Q, N = 1000003, 1000033, 256
for p in (P, Q):
    assert all(p % d for d in range(2, isqrt(p) + 1))
assert sum(comb(N-c, 2) * comb(c-1, 2) for c in range(3, N-1)) == comb(N, 5)
polys = json.loads((ROOT / 'class-polynomials.json').read_text())
def power_rows(d, p):
    coeff = list(map(int, polys[str(d)]))
    assert coeff[-1] == 1
    out = [(1, 0, 0, 0, 0, 0)]
    for _ in range(N):
        prior = out[-1]
        out.append(tuple((v - prior[-1] * c) % p
                         for v, c in zip((0,) + prior[:-1], coeff)))
    return out

def det(rows, p):
    # Laplace expansion into subset states, with no rank reduction.
    state = {0: 1}
    for row in rows:
        new = {}
        for mask, val in state.items():
            rest = 63 ^ mask
            while rest:
                bit = rest & -rest
                rest ^= bit
                col = bit.bit_length() - 1
                sgn = -1 if (mask >> col).bit_count() % 2 else 1
                to = mask | bit
                new[to] = (new.get(to, 0) + sgn * val * row[col]) % p
        state = new
    return state[63]

ds = (339, 348)
powers = {(d, p): power_rows(d, p) for d in ds for p in (P, Q)}
seen = set()
counts = Counter()
for line in (ROOT / 'span-exceptions.txt').read_text().splitlines():
    i, *tail = map(int, line.split())
    support = [0, *tail]
    assert len(support) == 6 and support == sorted(set(support)) and support[-1] <= N
    d = ds[i]
    tag = (d, *tail)
    assert tag not in seen
    seen.add(tag)
    assert det([powers[d, P][k] for k in support], P) == 0
    assert det([powers[d, Q][k] for k in support], Q) != 0
    counts[d] += 1
assert dict(counts) == {339: 8749, 348: 8696}
print("Prime and support counts verified.")
print(f"Span {N}: {comb(N, 5):,} normalized supports per order.")
print("Independent first- and second-prime determinants:", dict(counts))

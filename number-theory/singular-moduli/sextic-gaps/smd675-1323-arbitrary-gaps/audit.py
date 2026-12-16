#!/usr/bin/env python3
"""Independent exact check of cubic factorization and triple interval counts."""
import itertools
import json
from math import comb
from pathlib import Path

root = Path(__file__).resolve().parent
rows = [json.loads(s) for s in (root / "blocks-results.jsonl").read_text().splitlines()]
h = (
    -72439556854674001987775810026867243692368764040380416000000000000000000,
    160646066542491131624777841902946733373266611306233856000000000000000,
    24790720034570729021150166040824934325726349537312768000000000000,
    4449399299679990355983977223021057142086975948324864000000000,
    -13649922805621928254271947049916308437038520074240000000,
    42320664238412524773562978234934635103614353408000,
    1,
)
f = [tuple(map(int, c)) for c in rows[0]["quadraticCubic"]]
real = [0]*7
imag = [0]*7
for i, (a, b) in enumerate(f):
    for j, (c, d) in enumerate(f):
        real[i+j] += a*c - 21*b*d
        imag[i+j] += b*c - a*d
assert real == [4*x for x in h] and not any(imag) and f[-1] == (2, 0)

def admissible(a,b,c,d):
    t0 = []
    for t in range(3):
        e = [0,a,b,t,t+c,t+d]
        r = [sum(x%3 == k for x in e) for k in range(3)]
        if sorted(r) == [0,2,4]:
            m, v = r.index(0), r.index(2)
            if (sum(e)-6*m-(v-m)%3)%9 == 0:
                t0.append(t)
    return tuple(t0)

W = 64
A = list(itertools.combinations(range(1, W+1), 2))
chart = {(a,b,c,d):admissible(a,b,c,d) for a,b,c,d in itertools.product(range(9), repeat=4)}
info = [(a,b,a%9,b%9) for a,b in A]
n = filtered = labs = 0
for a,b,x,y in info:
    a1 = 17 + 165*b + 19*(2*a+b)
    a2 = 17 + 330*b + 38*a
    for c,d,z,w in info:
        low = max(769-d, b+1)
        # Strictly below either sufficient cutoff's maximum.
        high = max((a1 + 178*d + 32*c - 1)//5, (a2 + 32*(c+d) - 1)//151)
        if low <= high:
            n += high-low+1
            rs = chart[x,y,z,w]
            labs += len(rs)
            for t in rs:
                filtered += (high-t)//3 - (low-1-t)//3
s = rows[-1]["counts"]
assert s["blockShapes"] == comb(W,2)**2
assert (n, filtered, labs) == (s["candidateGaps"],s["mod9Gaps"],s["eligibleCharts"])
print("Verified exact quadratic cubic product.")
print(f"Triple interval count: {n:,}; admissible: {filtered:,}; charts: {labs:,}.")

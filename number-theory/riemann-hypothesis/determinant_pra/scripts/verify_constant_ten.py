#!/usr/bin/env python3
"""Exact integer/polynomial checks for constant_ten.md; no external libraries."""
from collections import defaultdict
from itertools import product

NAMES = ('r', 'v', 'H', 'U', 'E')
ZERO = (0,) * len(NAMES)

def add(a, b):
    out = defaultdict(int, a)
    for m, c in b.items():
        out[m] += c
    return {m: c for m, c in out.items() if c}

def neg(a):
    return {m: -c for m, c in a.items()}

def sub(a, b):
    return add(a, neg(b))

def mul(a, b):
    out = defaultdict(int)
    for m, c in a.items():
        for n, d in b.items():
            out[tuple(x+y for x, y in zip(m, n))] += c*d
    return {m: c for m, c in out.items() if c}

def const(k):
    return {ZERO: k} if k else {}

def scale(k, a):
    return mul(const(k), a)

def var(name):
    return {tuple(int(n == name) for n in NAMES): 1}

r, v, H, U, E = map(var, NAMES)
A = add(add(mul(r, H), mul(r, U)), add(scale(8, mul(v, U)), E))
B = add(mul(v, H), scale(10, mul(r, U)))
certificate = add(
    scale(10, mul(add(H, U), sub(v, r))),
    add(scale(9, mul(U, sub(scale(11, r), scale(10, v)))),
        sub(mul(r, U), scale(10, E))))
assert scale(10, sub(B, A)) == certificate

# Unrounded original lower-nine comparison: a main height >=9U pays
# precisely the codimension loss. No rank-fraction estimate is needed
# for this last arithmetic step (it remains needed upstream).
A9 = add(add(mul(r, H), mul(r, U)), scale(9, mul(v, U)))
B9 = add(mul(v, H), scale(10, mul(r, U)))
assert sub(B9, A9) == mul(sub(v, r), sub(H, scale(9, U)))

# The old lower-nine terminal rows do not imply scalar ten.
N, level, r, v = 1, 5, 10, 11
H, gp, gm, vp, eu = 0, 0, 0, 0, 0
U, W, T, vm, el = 10, 0, 110, 1000, 10
A = 2*N*N*level
assert 1 <= r <= v and N >= 1 and level >= 5
assert A*v <= (A+1)*r
assert 10*(eu+el) <= r*U
assert vp+r*T+2*r*gm <= vm+r*H+r*W+r*U+2*r*gp+eu
assert v*H+2*r*gp+vm <= vp+9*v*U+2*r*gm+el
assert T > W+10*U
assert T <= W+11*U

# A bounded consistency check supplements, but is not needed for, the
# exact symbolic identity. Check the reduced inequality with lower eight.
checked = 0
for r, v, H, U, E in product(range(1, 16), range(1, 17), range(5), range(5), range(8)):
    if r <= v and 10*v <= 11*r and 10*E <= r*U:
        assert r*H+r*U+8*v*U+E <= v*H+10*r*U
        checked += 1

print('PASS: exact polynomial certificate for scalar ten')
print('PASS: unrounded main-height/codimension polynomial identity')
print('PASS: original terminal-row countermodel to scalar ten')
print(f'PASS: {checked} bounded consistency cases for the new reserve')
print('These are arithmetic checks; no Lean compilation or unconditional PRA proof is claimed.')

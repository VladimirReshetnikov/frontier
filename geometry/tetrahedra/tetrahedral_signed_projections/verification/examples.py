"""Supplementary checks of the examples and local formulas. Standard library only.

The two complete verifiers are symcheck.py and verify.cpp with direct.hpp.
No sampling in this file is used for a universal claim.
"""
from itertools import combinations, product
from fractions import Fraction as F

assert __debug__


def chain(points):
    """Compute both support envelopes at every possible breakpoint."""
    heights = [1-x-y for x, y in points]
    s = max(heights)
    d = [min(p[i] for p, c in zip(points, heights) if c == s) for i in (0, 1)]
    g = s*(1-s-sum(d))
    for i in (0, 1):
        lines = [(h, -p[i]) for h, p in zip(heights, points)]
        cand = {(a-c)/(d-b) for (a, b), (c, d) in combinations(lines, 2) if b != d}
        for t in cand:
            if t <= 0:
                continue
            z = max(a+b*t for a, b in lines)
            slopes = [b for a, b in lines if a+b*t == z]
            g += z*(max(slopes)-min(slopes))
    return s, g


def check_witnesses(points):
    s, g = chain(points)
    assert g >= 0
    h = 1-s-min(x for x, y in points)-min(y for x, y in points)
    assert h >= 0
    for (x, y), (v, w) in product(points, repeat=2):
        assert g >= s*(1-s-x-w)-h*((s-1+x+y)+(s-1+v+w))
    return s, g


refs = [(F(0), F(1)), (F(1), F(0))]
example = refs+[(F(-1, 10), F(9, 10)), (F(13, 20), F(1, 20))]
assert check_witnesses(example) == (F(3, 10), F(4, 25))
print("Signed example   sigma = 3/10, gain = 4/25   PASS")
grid = list(product([F(t, 4) for t in range(-2, 7)], repeat=2))
count = 0
for p, q in combinations([p for p in grid if p not in refs], 2):
    check_witnesses(refs+[p, q])
    count += 1
print(f"Planar hulls     {count} hulls, 16 ordered witness pairs per hull   PASS")


def identity(g):
    # Evaluate Section 10 exactly at either end of the bracket for g.
    # Each displayed entry is affine in g once the scale penalties vanish.
    k, D, R, s = F(5, 19), F(9, 5), F(24, 5), F(1)
    G = 4*g-1
    v = 3*s*G-3
    J = (R+F(9, 2))*s*v/D-3*G
    l = 2*(2*s*k*g-F(1, 2))
    c = k/2+s*k*k*g/3
    assert k-2*c < 0
    assert J > D*4*k*g
    h = v-D*k
    assert h > 1
    return (h+D*l+D*D*(k-2*c), h+D*l-D*D*c, h+D*l, h+D*l/2)


bracket = F(6299605, 10**7), F(6299606, 10**7)
assert 4*bracket[0]**3 < 1 < 4*bracket[1]**3
for g in bracket:
    for val, low in zip(identity(g), (3852, 60, 4794, 7826)):
        assert low < val*10000 < low+1
print("Identity matrix  four enclosures and slack diagonal   PASS")

# Coefficients of the difference in the proof of the triangle lemma.
def multiply(a, b):
    result = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            result[i+j] += x*y
    return result


assert multiply((1, -2, 1), (-3, 0, 3, 2, 1)) == [-3, 6, 0, -4, 0, 0, 1]
z = F(766,1000)
assert z**3 < F(9,20) and z**4+2*z**3+3*z*z-3 > 0
for x in (F(82, 100), F(113, 100)):
    assert 15*x/2-23*x*x/6-F(9, 8) > F(22, 9)
assert ((F(684, 1000)+3-F(1, 4))/3)**3 < F(3, 2)
assert ((F(685, 1000)+3-F(1, 4))/3)**3 > F(3, 2)
print("Triangle factorization and scalar comparisons   PASS")

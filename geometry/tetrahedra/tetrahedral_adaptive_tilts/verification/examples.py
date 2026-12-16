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
    face = [(x,y) for x,y in points if x+y == 1-s]
    hi = max(0,min(x for x,y in face))
    hm = max(0,min(y for x,y in face))
    for (x, y), (v, w) in product(points, repeat=2):
        assert g >= s*(1-s-x-w)-hi*(s-1+x+y)-hm*(s-1+v+w)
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


# Hermite interpolation at (7/6)^3-1.
a,b = F(1752,889), F(24624,112903)
u = F(7,6)
z0 = u**3-1
assert 3+a*z0-b*z0*z0 == 3*u*u
assert a-2*b*z0 == 2/u
print("Hermite minorant value and derivative   PASS")


def identity(g):
    # Each displayed entry is affine in g once the penalties vanish.
    k, D, R, s = F(1,2), F(2), F(5), F(1)
    G = 4*g-1
    v = 3*s*G-3
    J = (R+F(9,2))*s*v/D-3*G
    l = 2*(a*s*k*g-F(1,2))-k
    c = k/2+s*b*k*k*g
    assert k-2*c < 0
    assert J > D*2*a*k*g
    return (v+D*l+D*D*(k-2*c), v+D*l-D*D*c,
            v+D*l, v+D*(l-k)/2, v-D*k)


bracket = F(6299605, 10**7), F(6299606, 10**7)
assert 4*bracket[0]**3 < 1 < 4*bracket[1]**3
for g in bracket:
    for val, low in zip(identity(g), (7677,-949,10425,8010,5595)):
        assert low < val*10000 < low+1
print("Identity matrix  five enclosures and zero penalties   PASS")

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
for x in (F(85, 100), F(112, 100)):
    assert 15*x/2-23*x*x/6-F(9, 8) > F(123, 50)
assert ((F(684, 1000)+3-F(1, 4))/3)**3 < F(3, 2)
assert ((F(685, 1000)+3-F(1, 4))/3)**3 > F(3, 2)
print("Triangle factorization and scalar comparisons   PASS")

# Check second derivative bounds after clearing positive denominators.
assert F(2,3)**3 > F(49,100)**3 * (2-F(815,1000))**5
assert 2*F(18,100)*(1+F(100,82))/9 < F(9,100)
assert F(4,5)**2 > F(5,6)**3 # (4/5)^(-2/3) < 6/5
assert 3**3*F(4,5) < (F(386,1000)+3-F(6,10))**3
x,y,d = F(123,100), F(1425,1000), F(61,200)
assert 2*x+(2-2*x)*y+y*y/3 > F(247,100)
assert 2+2*d-d*d-(x-1)**2 > 2*x
assert F(27,1)/(3+2*x) == F(450,91)
assert 1-(F(450,91)-F(9,2))/(F(243,49)-F(9,2)) == F(2,65)
assert 1-(F(27,5)-F(9,2))/(F(45,8)-F(9,2)) == F(1,5)
print("Extended intervals and final ratios   PASS")

# Four-cycle test, including rational brackets for the row obstruction.
lo,hi = F(91082008,10**8),F(91082009,10**8)
assert 2*lo**3+3*lo**2 < 4 < 2*hi**3+3*hi**2
p = 6*(3*lo-1-hi**3)/(4+hi**3)
q = 6*(3*hi-1-lo**3)/(4+lo**3)
assert F(1232460,10**6)<p<q<F(1232461,10**6)
assert F(4940602,10**6)<27/(3+2*q)<27/(3+2*p)<F(4940603,10**6)
assert (F(8,3)+F(4,9)*F(107,1000))**3 < 20
assert q/3<F(42,100) and (1-q/3)/2>F(1,4)
print("Row obstruction and four-cycle estimate   PASS")
t = F(3,5)
assert t*(1+(1-t)**2) == F(87,125)
assert (2+t)**3/(27*t*(1+(1-t)**2)) == F(2197,2349)
assert 27*F(2197,2349)/(3+2*p) < F(4621,1000)
print("Explicit four-cycle enclosure   PASS")

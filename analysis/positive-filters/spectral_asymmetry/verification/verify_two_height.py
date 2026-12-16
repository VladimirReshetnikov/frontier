#!/usr/bin/env python3
"""Verify the two-height lower bound for square-spectrum gaps.

Every proof comparison uses fractions or integers.  Decimal text is rounded
outwards only after the comparisons.  No third-party packages are required.
"""

from fractions import Fraction as F
from math import factorial, isqrt

T, U, k = F(27, 4), F(169, 20), F(7, 6)
degree = 60
scale = 10**70

# On 0 <= z <= 10, the tail after degree 60 of either hyperbolic
# Maclaurin series is bounded by the tail of exp(z), geometrically.
tail = F(10**(degree + 1), factorial(degree + 1)) / (1 - F(10, degree + 2))


def hyperbolic(z, parity):
    assert 0 <= z <= 10
    partial = sum(z**j / factorial(j) for j in range(parity, degree + 1, 2))
    return partial, partial + tail


def moments(s):
    """Enclosures of integral from 1 to sqrt(s) of (s-x^2)^j dx."""
    root = isqrt((scale**2 * s.numerator) // s.denominator)
    lo = F(root, scale) - 1
    hi = F(root + 1, scale) - 1
    yield lo, hi
    for j in range(1, degree + 1):
        # Integrate the derivative of x*(s-x*x)^j.
        lo = (2*j*s*lo - (s-1)**j) / (2*j+1)
        hi = (2*j*s*hi - (s-1)**j) / (2*j+1)
        yield lo, hi


def integrals(s):
    rows = list(moments(s))
    # Integral of sinh(k*(s-x^2))/k.  Its Taylor coefficients are positive.
    p_lo = sum(k**(j-1)*rows[j][0]/factorial(j) for j in range(1, degree+1, 2))
    p_hi = sum(k**(j-1)*rows[j][1]/factorial(j) for j in range(1, degree+1, 2))
    assert 0 <= k*(s-1) <= 10
    p_hi += rows[0][1]*tail/k
    return rows[1], (p_lo, p_hi)


def decimal_interval(lo, hi, places=12):
    multiple = 10**places
    a = (lo * multiple).__floor__()
    b = (hi * multiple).__ceil__()
    def fixed(n):
        return f"{n // multiple}.{n % multiple:0{places}d}"
    return f"[{fixed(a)}, {fixed(b)}]"


ct_lo, ct_hi = hyperbolic(k*T, 0)
cu_lo, cu_hi = hyperbolic(k*U, 0)
st_lo, st_hi = hyperbolic(k*T, 1)
su_lo, su_hi = hyperbolic(k*U, 1)
r_lo = (cu_lo-1)/(ct_hi-1)
r_hi = (cu_hi-1)/(ct_lo-1)
z = k*(U-T)
b_lo, b_hi = [v/z for v in hyperbolic(z, 1)]
assert b_lo >= 1 and r_lo > 0

# At height 0, K(U)-R*K(T) lies in [a_lo,a_hi].
# The other endpoint T is exact: B*(U-T) = K(U-T).
a_lo = (su_lo-r_hi*st_hi)/k
a_hi = (su_hi-r_lo*st_lo)/k
assert max(abs(a_lo), abs(a_hi)) < r_lo*T+b_lo*U

it, pt = integrals(T)
iu, pu = integrals(U)
assert min(it[0], iu[0], pt[0], pu[0]) > 0
n_lo = r_lo*it[0]+b_lo*iu[0]+pu[0]-r_hi*pt[1]
n_hi = r_hi*it[1]+b_hi*iu[1]+pu[1]-r_lo*pt[0]
d_lo = (r_lo*T*T+b_lo*U*U)/2
d_hi = (r_hi*T*T+b_hi*U*U)/2
assert min(n_lo, d_lo) > 0
bound_lo, bound_hi = n_lo/d_hi, n_hi/d_lo
assert bound_lo > F(233025420303, 10**12)

print("R", decimal_interval(r_lo, r_hi))
print("B", decimal_interval(b_lo, b_hi))
print("integrated zero weight", decimal_interval(n_lo, n_hi))
print("support coefficient", decimal_interval(d_lo, d_hi))
print("ratio", decimal_interval(bound_lo, bound_hi))
print("PASS: the ratio exceeds 0.233025420303.")

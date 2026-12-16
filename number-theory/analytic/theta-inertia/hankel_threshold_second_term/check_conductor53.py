#!/usr/bin/env python3
"""Interval certificates for conductor 53. Requires Python 3 and mpmath >= 1.3.

The script first locates the rightmost change of theta sign. It independently
certifies the first indefinite Hankel degree for each of five finite shifts.
All sign decisions use outward interval arithmetic. On failed enclosure the
script stops. The printed coefficients use natural logarithms.
"""
from math import factorial
from mpmath import iv

iv.dps = 320
Q = 53
MAX_ORDER = 68
GRID = 512
CUTOFF = 11 * GRID // 2
PAD = iv.mpf("1e-290")
SMALL = iv.mpf("1e-425")


def chi(n):
    legendre = pow(n, (Q - 1) // 2, Q)
    return -1 if legendre == Q - 1 else legendre


def theta_polynomial(y, derivative=False):
    # D(y) = sum chi(n) y**(n*n-1).  On 0 <= y <= .91 the value
    # and derivative tails beyond n=64 are below 1e-160: the first
    # omitted bound is 65**2 * .91**(65**2-2) and the ratio is < 1/2.
    assert y >= 0 and y <= iv.mpf(".91")
    err = iv.mpf(["-1e-160", "1e-160"])
    total = iv.mpf(0)
    for n in range(1, 65):
        h = n*n - 1
        if derivative:
            if h:
                total += chi(n) * h * y**(h - 1)
        else:
            total += chi(n) * y**h
    return total + err


def theta_variable(t):
    return iv.exp(-iv.pi * iv.exp(2*t) / Q)


def sign_boundary():
    # D > 0 for y <= .75 because 1 - y**3/(1 - y**5) > 0.
    assert 1 - iv.mpf(".75")**3 / (1 - iv.mpf(".75")**5) > 0
    for k in range(750, 890):
        band = iv.mpf([k, k+1]) / 1000
        assert theta_polynomial(band) > 0
    for k in range(890, 905):
        band = iv.mpf([k, k+1]) / 1000
        assert theta_polynomial(band, derivative=True) < 0
    left = iv.mpf("0.291851451055200611434")
    right = iv.mpf("0.291851451055200611436")
    for t in (left, right):
        y = theta_variable(t)
        assert y > iv.mpf(".890") and y < iv.mpf(".905")
    assert theta_polynomial(theta_variable(left)) < 0
    assert theta_polynomial(theta_variable(right)) > 0
    # y(t) decreases strictly, so all points to the right have K > 0.
    crossing = iv.mpf([left.a, right.b])
    c = iv.pi / Q
    lower_linear = (iv.log(iv.sqrt(iv.pi/2)/(c*crossing))-1)/(4*crossing) - iv.mpf(1)/2
    upper_linear = (iv.log(1/(c*crossing))-iv.mpf(1)/2)/(4*crossing) - iv.mpf(1)/2
    for label, coefficient in [("m log m", 1/(4*crossing)),
                               ("m log log m", 1/(8*crossing)),
                               ("linear lower bound", lower_linear),
                               ("linear upper bound", upper_linear)]:
        scale = 10**17
        low = int((coefficient*scale).a)
        high = int((coefficient*scale).b) + 1
        print(f"{label} coefficient lies in [{low}/{scale}, {high}/{scale}]")


def central_moments():
    # For |Im z|=1/2 use K(-z)=K(z). At x=Re z>=0, a=1/40 is below
    # (pi/53) cos(1), and the theta sum is <= exp(-a exp(2x))/(1-exp(-3a)).
    # Since exp(x-a exp(2x)) <= 5, |K(x+-i/2)| <= 150 exp(-x/2).
    # Thus the L1 norm on either strip boundary of z**(2j) K(z) is
    # <= B=1200*2**(2j)*(2j)!. Poisson summation with a contour shift
    # bounds the whole-line trapezoid error by 2B/(exp(pi*GRID)-1).
    bnd = 1200 * 2**(2*MAX_ORDER) * factorial(2*MAX_ORDER)
    assert 2*bnd/(iv.exp(iv.pi*GRID)-1) < PAD/3

    # For real t=5.5+u, c exp(2t) > 3500(1+2u), t**(2j) <=
    # 5.5**136 exp(25u); summing the omitted trapezoid tail is bounded by
    # the geometric series below, uniformly through order 68.
    grid_tail = (8 * iv.mpf("5.5")**(2*MAX_ORDER) * iv.exp(3-3500)
                 / (GRID*(1-iv.exp(iv.mpf(-6900)/GRID))))
    assert grid_tail < PAD/3

    # The Gaussian n-tail at a kept lattice point is < 20*SMALL, since
    # its successive ratios are <= exp(-3*pi/53). Multiplication by the
    # kernel prefactor and the largest t**(2j) costs less than PAD/3.
    series_tail = (4*(CUTOFF+1)/iv.mpf(GRID) * iv.exp(3)
                   * iv.mpf("5.5")**(2*MAX_ORDER) * 20 * SMALL)
    assert series_tail < PAD/3

    moments = [iv.mpf(0) for _ in range(MAX_ORDER+1)]
    coeff = [chi(n) for n in range(151)]
    for i in range(CUTOFF+1):
        t = iv.mpf(i)/GRID
        u = iv.pi*iv.exp(2*t)/Q
        y = iv.exp(-u)
        total = iv.mpf(0)
        for n in range(1, 151):
            term = y**(n*n)
            if term < SMALL:
                break
            total += coeff[n]*term
        else:
            raise AssertionError("increase theta truncation")
        # Whole-line trapezoid on an even integrand. K(t)=2*exp(t/2)*sum.
        w = (2 if i == 0 else 4)*iv.exp(t/2)*total/GRID
        x = t*t
        for j in range(MAX_ORDER+1):
            moments[j] += w
            w *= x
    padding = iv.mpf([-PAD.b, PAD.b])
    return [v+padding for v in moments]


def first_negative(moments, shift):
    # Unpivoted Cholesky agrees with the signs of successive Schur
    # complements while the leading block is positive definite.
    lower = []
    for i in range((len(moments)-1-shift)//2+1):
        row = []
        for j in range(i):
            cross = sum((a*b for a, b in zip(row, lower[j])), iv.mpf(0))
            row.append((moments[shift+i+j]-cross)/lower[j][j])
        pivot = moments[shift+2*i] - sum((v**2 for v in row), iv.mpf(0))
        if pivot < 0:
            return i
        assert pivot > 0, f"undecided pivot for m={shift}, r={i}"
        lower.append(row + [iv.sqrt(pivot)])
    raise AssertionError(f"higher moments needed for shift {shift}")


if __name__ == "__main__":
    sign_boundary()
    moments = central_moments()
    for m, expected in enumerate((5, 12, 19, 26, 32)):
        degree = first_negative(moments, m)
        assert degree == expected
        print(f"shift m={m}: first negative degree {degree}, size {degree+1}")

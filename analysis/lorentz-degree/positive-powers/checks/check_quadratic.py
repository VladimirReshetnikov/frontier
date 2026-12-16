#!/usr/bin/env python3
"""Exact thresholds for c = 4 sqrt(2)-5, represented in Z[sqrt(2)]."""
from math import isqrt


def negative(x, y):
    """Sign of x+y*sqrt(2) from signs and exact comparison of squares."""
    if x >= 0:
        return y < 0 and x*x < 2*y*y
    return y <= 0 or x*x > 2*y*y


def half_coefficients(m, r):
    # The quadratic factor is 1+(10-8 sqrt(2))z+z². For F equal to
    # the polynomial, D F' = N F where D=(1+z) times this factor.
    den = [(11, -8), (11, -8), (1, 0)]  # coefficients D_1,D_2,D_3
    num = [(r+10*m, -8*m), (10*r+12*m, -8*(r+m)), (r+2*m, 0)]
    last = [(1, 0), (0, 0), (0, 0)]
    yield last[0]
    for k in range((r+2*m)//2):
        x, y = 0, 0
        for j, (u, v) in enumerate(last):
            a = num[j][0] - (k-j)*den[j][0]
            b = num[j][1] - (k-j)*den[j][1]
            x += a*u + 2*b*v
            y += a*v + b*u
        x, xr = divmod(x, k+1)
        y, yr = divmod(y, k+1)
        if xr or yr:
            raise ArithmeticError("nonintegral coefficient coordinates")
        yield x, y
        last = [(x, y), last[0], last[1]]


def first_negative(m, r):
    return next((j for j, value in enumerate(half_coefficients(m, r))
                 if negative(*value)), None)


def independent_sign(x, y):
    # floor(|y| sqrt(2)) is never exact for nonzero y.
    if y >= 0:
        return x + isqrt(2*y*y) < 0
    return x - isqrt(2*y*y) - 1 < 0


def direct(m, r):
    coeffs = [(1, 0)]
    for factor in [[(1, 0), (10, -8), (1, 0)]]*m + [[(1, 0), (1, 0)]]*r:
        new = [(0, 0)]*(len(coeffs) + len(factor) - 1)
        for i, (x, y) in enumerate(coeffs):
            for j, (u, v) in enumerate(factor):
                a, b = new[i+j]
                new[i+j] = a + x*u + 2*y*v, b + x*v + y*u
        coeffs = new
    return coeffs


def main():
    for m in range(1, 7):
        for r in range(20):
            coeffs = direct(m, r)
            assert coeffs[:len(coeffs)//2 + len(coeffs)%2] == list(half_coefficients(m, r))
            assert all(negative(x, y) == independent_sign(x, y) for x, y in coeffs)
    print("m\tR_exact\tR_minus_2m\tnegative_index_at_R_minus_1")
    for m in range(1, 101):
        # Start near the proposed threshold, then search in either direction.
        r = 2*m + 2
        while first_negative(m, r) is not None:
            r += 1
        while r > 0 and first_negative(m, r-1) is None:
            r -= 1
        witness = first_negative(m, r-1)
        assert witness is not None and first_negative(m, r) is None
        print(m, r, r-2*m, witness, sep="\t")


if __name__ == "__main__":
    main()

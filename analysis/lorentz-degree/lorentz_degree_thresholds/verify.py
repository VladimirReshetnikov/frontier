#!/usr/bin/env python3
"""Exact checks for Lorentz degrees of 2 + T_n((1+n^-2)x). Python 3.10+."""
from fractions import Fraction as Q
from math import comb, factorial
from decimal import Decimal, localcontext


def sum_bounds(terms):
    """Add closed rational intervals."""
    return (sum(a for a, _ in terms), sum(b for _, b in terms))


def scale(bounds, m, M=None):
    if M is None:
        M = m
    products = [x * y for x in bounds for y in (m, M)]
    return min(products), max(products)


def decimal(q, digits=13):
    with localcontext() as ctx:
        ctx.prec = digits
        return str(Decimal(q.numerator) / Decimal(q.denominator))


def h_derivative(j):
    # H(a) = cosh(sqrt(2a)).  Successive summands in H^(j)(1)
    # have ratio 1/((m+1)(2m+2j+1)), decreasing after m = 0.
    term = Q(2**j * factorial(j), factorial(2*j))
    total = 0
    for m in range(24):
        total += term
        term /= (m+1)*(2*m+2*j+1)
    return total, total + 2*term


def boundary(k, a, b):
    # The requested coefficients include the constant contribution 2.
    terms = [(Q(2), Q(2))]
    for j in range(k+1):
        coefficient = comb(k, j) * (-2)**j
        terms.append(scale(h_derivative(j), min(coefficient/a**j, coefficient/b**j),
                           max(coefficient/a**j, coefficient/b**j)))
    return sum_bounds(terms)


def verify_kappa():
    # With u=1/n^2, T_n(1+a*u)=H(a)+u R(a)+O(u^2), R(a)=-a^2 H'(a)/6.
    # The derivative of the larger quadratic root in normalized units is
    # kappa = -(d/du of the defining polynomial)/(d/dc of that polynomial).
    c_lo = Q(85823801179440774417, 10**20)
    c_hi = Q(85823801179440774418, 10**20)
    assert boundary(2, c_lo, c_lo)[1] < 0 < boundary(2, c_hi, c_hi)[0]
    h0, h1, h2, h3 = [h_derivative(j) for j in range(4)]
    A = sum_bounds([(2,2), h0])
    r0 = scale(h1, Q(-1,6))
    r1 = scale(sum_bounds([scale(h1,2), h2]), Q(-1,6))
    r2 = scale(sum_bounds([scale(h1,2), scale(h2,4), h3]), Q(-1,6))

    # The numerator before its minus sign is
    # R c^2 - A c - 4(H'+R')c + 4H' + 4(2H''+R'').
    numerator = sum_bounds([
        scale(r0, c_lo*c_lo, c_hi*c_hi), scale(A, -c_hi, -c_lo),
        scale(sum_bounds([h1,r1]), -4*c_hi, -4*c_lo), scale(h1,4),
        scale(sum_bounds([scale(h2,2),r2]),4)
    ])
    derivative = sum_bounds([scale(A, 2*c_lo, 2*c_hi), scale(h1,-4)])
    assert derivative[0] > 0
    kappa = scale(numerator, -1/derivative[0], -1/derivative[1])
    lower = Q(52772104590004321, 10**17)
    upper = Q(52772104590004322, 10**17)
    assert lower < kappa[0] <= kappa[1] < upper
    print(f'{decimal(lower,19)} < kappa < {decimal(upper,19)}')


def analytic_checks():
    lo = Q(8582380117944077, 10**16)
    hi = Q(8582380117944078, 10**16)
    assert boundary(2, lo, lo)[1] < 0 < boundary(2, hi, hi)[0]
    # On this bracket, the derivative of c^2(2+b_2(c)) is positive.
    H0, H1 = h_derivative(0), h_derivative(1)
    assert 2*(2+H0[0])*lo-4*H1[1] > 0
    print('Larger zero c* of c^2 (2+b_2)')
    print(f'{decimal(lo,17)} < c* < {decimal(hi,17)}')
    verify_kappa()
    a, b = Q(85823, 100000), Q(85825, 100000)
    print(f'Boundary coefficient enclosures on [{a}, {b}]')
    for k in (0, 1, 3, 4, 5, 6):
        lower, upper = boundary(k, a, b)
        assert lower > 0
        low_units = (10000*lower).__floor__()
        high_units = (10000*upper).__ceil__()
        print(f'k={k}: [{decimal(Q(low_units,10000))}, {decimal(Q(high_units,10000))}]')

    # Verify constants used in the Sonin-energy bound for c in [17/20,7/8], m>=29.
    a, b, m = Q(17,20), Q(7,8), 29
    rho = 1/(1-1/(a*m))
    A, R, J, S = Q(181,100), Q(1043,1000), Q(32,1000), Q(174,1000)
    # Geometric majorant for the Taylor remainder of exp(1/(2a)).
    x = 1/(2*a)
    e_upper = sum(x**j/factorial(j) for j in range(10)) + x**10/factorial(10)/(1-x/11)
    assert e_upper < A and rho < R and b*rho/m < J and b/m < S*S
    remainder = Q(199,100) - S*(A*R-Q(5,4))
    assert remainder > 0 and A*A*R*(1+J) < remainder*remainder
    print('Certified |b_k| < 1.99 for all k >= 7, 17/20 <= c <= 7/8.')


def coefficients(n):
    """Integer monomial coefficients of n^(2n) [2+T_n(s(1-2t))]."""
    a = n*n+1
    previous, current = [1], [a, -2*a]
    for _ in range(2, n+1):
        following = [0]*(len(current)+1)
        for j, value in enumerate(current):
            following[j] += 2*a*value
            following[j+1] -= 4*a*value
        for j, value in enumerate(previous):
            following[j] -= n**4 * value
        previous, current = current, following
    current[0] += 2*n**(2*n)
    return current


def quadratic_degree(f):
    """Ceiling of the larger root of D(D-1) times coefficient k=2."""
    A, B, C = f[0], 2*f[1]-f[0], 2*f[2]-2*f[1]
    evaluate = lambda D: (A*D+B)*D+C
    low = -B//(2*A)
    assert evaluate(low) < 0
    high = max(2*low, 1)
    while evaluate(high) < 0:
        high *= 2
    while high-low > 1:
        mid = (low+high)//2
        if evaluate(mid) < 0:
            low = mid
        else:
            high = mid
    return high


def bernstein_numerators(f, D):
    """Integer Newton forward differences, normalized by the positive (D)_n.

    The normalized Bernstein coefficient at k is sum_j f_j (k)_j/(D)_j.
    Thus its j-th forward difference at 0, after scaling by (D)_n,
    is f_j j! (D-j)_(n-j). Only half the array is needed by evenness.
    """
    n = len(f)-1
    multiplier = 1
    diffs = [0]*(n+1)
    for j in range(n,-1,-1):
        diffs[j] = f[j]*factorial(j)*multiplier
        multiplier *= D-j+1
    for k in range(D//2+1):
        yield k, diffs[0]
        for j in range(n):
            diffs[j] += diffs[j+1]


def finite_checks():
    print('Finite-degree checks: n, exact Lorentz degree, negative indices')
    print('at degree one less in the left half (right half by symmetry)')
    f = coefficients(2)
    D2 = next(D for D in range(2,10) if all(v>=0 for _,v in bernstein_numerators(f,D)))
    assert D2 == 5 and quadratic_degree(f) == D2
    print('  2      5  [2]   (separate direct search, equal to quadratic ceiling)')
    for n in [*range(4,130,2),160,192,256]:
        f = coefficients(n)
        D = quadratic_degree(f)
        negative = [k for k,v in bernstein_numerators(f,D-1) if v < 0]
        assert 2 in negative and all(v>=0 for _,v in bernstein_numerators(f,D))
        print(f'{n:3d}  {D:5d}  {negative}')


if __name__ == '__main__':
    analytic_checks()
    finite_checks()

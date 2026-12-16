"""Exact rational checks for the edge of the Bernstein coefficient array."""
from fractions import Fraction as Q
from math import comb, factorial


def derivative_interval(j, terms=45):
    """Enclose the j-th derivative at 2 of f(x)=cosh(sqrt(x))."""
    term = Q(factorial(j), factorial(2*j))
    partial = term
    for h in range(1, terms):
        term /= h * (2*j + 2*h - 1)
        partial += term
    first_omitted = term / (terms * (2*j + 2*terms - 1))
    return partial, partial + 2*first_omitted


values = [derivative_interval(j) for j in range(100)]
d_lo = Q("0.85823801179440774417308913178938383355768")
d_hi = Q("0.85823801179440774417308913178938383355769")


def boundary_interval(k, lo, hi):
    lower = upper = Q(2)
    for j in range(k+1):
        a, b = values[j]
        m = comb(k, j) * 4**j
        left, right = m*a / hi**j, m*b / lo**j
        if j % 2:
            lower -= right
            upper -= left
        else:
            lower += left
            upper += right
    return lower, upper


assert boundary_interval(2, d_lo, d_lo)[1] < 0
assert boundary_interval(2, d_hi, d_hi)[0] > 0
assert 2*(2+values[0][0])*d_lo - 8*values[1][1] > 0
candidates = [(boundary_interval(k, d_lo, d_hi)[0], k)
              for k in range(100) if k != 2]
minimum, index = min(candidates)
assert minimum > Q('0.1848') and index == 19
print("The larger root lies in the exact decimal enclosure given in the source.")
print("For 0 <= k < 100 excluding k=2, all edge coefficients exceed 1/10.")
print("Smallest certified lower bound, rounded for display:", float(minimum), "at k =", index)

"""Finite checks for the mathematical review. Python 3, standard library only."""

from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
from math import comb


def require(condition, case):
    if not condition:
        raise ArithmeticError(case)


def binomial_variations():
    """Differentiate each cylinder probability directly, including endpoints."""
    count = 0
    for n in range(1, 31):
        for j in range(13):
            q = Q(j, 12)
            r = 1 - q
            total = 0
            for k in range(n + 1):
                up = k * q**(k-1) * r**(n-k) if k else 0
                down = (n-k) * q**k * r**(n-k-1) if k < n else 0
                total += comb(n, k) * abs(up - down)
            peak = max(comb(n-1, k) * q**k * r**(n-1-k) for k in range(n))
            require(total == 2*n*peak, (q, n))
            count += 1
    return count


def tv(p, q):
    return sum(abs(x-y) for x, y in zip(p, q)) / 2


def conditional_variation():
    """Realize all feasible triples on a rational grid by three or four atoms."""
    count = 0
    for i, j in combinations_with_replacement(range(1, 25), 2):
        e, d = Q(i, 24), Q(j, 24)
        for m in range(j-i, 25):
            delta = Q(m, 24)
            if delta <= d:
                p, q = (1-d, d-delta, delta), (1-e, e, 0)
            else:
                p, q = (1-delta, delta-d, d, 0), (1-e, 0, 0, e)
            require(min(*p, *q) >= 0 and sum(p) == sum(q) == 1, (p, q))
            require(tv(p, q) == delta, (e, d, delta))
            cp = [x/d for x in p[-2:]]
            cq = [x/e for x in q[-2:]]
            require(tv(cp, cq) == min(1, delta/d), (cp, cq))
            count += 1
    return count


def support_depth():
    """Enumerate sumsets and test the prescribed valuation difference."""
    for d in range(2, 9):
        b = 4*d
        exponents = [b**j for j in range(d-1)]
        target = sum(exponents)
        scales = {0, b**(d-1), *exponents, *(2*g for g in exponents)}
        small = {sum(t) for t in combinations_with_replacement(scales, d-2)}
        require(2*target < b**(d-1), d)
        require(all(x+target not in small for x in small), d)
        require(target-exponents[0] in small, d)
    return 7


def prony_shear():
    """Check Taylor coefficients by finite differences at ordinary rational h."""
    count = 0
    for h, z in product(map(Q, range(1, 8)), [Q(1, 2), Q(3), Q(-2, 3)]):
        da = (z/h**2, z/(2*h**2))
        dw = (2*z/h**3, -2*z/h**3)
        for k in range(4):
            def moment(s):
                return sum((w+s*v)*(x+s*u)**k
                           for x, w, u, v in zip((0, h), (1, 2), da, dw))
            # Degree at most four, so the symmetric five-point rule is exact.
            linear = (moment(-2)-8*moment(-1)+8*moment(1)-moment(2))/12
            require(linear == (z if k == 3 else 0), (k, h, z))
            if k == 1:
                require(moment(1)-moment(0) == z**2/h**5, (h, z))
            count += 1
    return count


if __name__ == "__main__":
    for test in (binomial_variations, conditional_variation, support_depth, prony_shear):
        print(f"{test.__name__}  {test()} cases passed")

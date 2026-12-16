#!/usr/bin/env python3
"""
Exact and numerical checks of the elementary identities used in the
examples of the paper (Sections 4 and 6).  Nothing here tests a
transcendence statement.

  (1) Constant terms.  For L = x_1 + ... + x_n + 1/(x_1...x_n) the constant
      term of L^((n+1)m) is ((n+1)m)!/(m!)^(n+1) and the constant term of L^j
      vanishes when (n+1) does not divide j  (n = 1,...,4, small m), exactly.
  (2) Apery numbers.  For
         L = (x+y)(z+1)(x+y+z)(y+z+1)/(xyz)
      the constant term of L^m is  sum_k C(m,k)^2 C(m+k,k)^2  (m <= 6), exactly,
      and the sum of the coefficients of L is 36.
  (3) Torus integral.  For n = 2 and s = 1/5 the integral of
         dx dy / (x y (1 - s L(x,y)))   over |x| = |y| = 1
      equals (2 pi i)^2 * sum_m (3m)!/(m!)^3 s^(3m), numerically.
  (4) Gamma products.  Gamma(x)^N / Gamma(N x) = prod_{j=1}^{N-1} B(x, j x),
      numerically for several rational x.
  (5) Quadric cone.  For random nondegenerate quadratic forms in r = 3,4,5
      variables, the projection of the cone {q = 0} to any r-1 coordinates has
      Jacobian of full rank at a random point (so it is dominant).

Requires sympy and mpmath.  Run:  python3 check_identities.py
"""
from math import comb, factorial
import random

import mpmath as mp
import sympy as sp


def constant_term_power(poly_num, den_monomial_exp, gens, m):
    """Constant term of (poly_num / prod gens^den_monomial_exp)^m."""
    p = sp.Poly(sp.expand(poly_num ** m), *gens)
    target = tuple(e * m for e in den_monomial_exp)
    return p.coeff_monomial(target)


def check_fermat_type():
    for n in range(1, 5):
        xs = sp.symbols("x1:%d" % (n + 1))
        prod = 1
        for x in xs:
            prod *= x
        num = sum(x * prod for x in xs) + 1          # L = num / (x1...xn)
        for j in range(0, 2 * (n + 1) + 1 if n < 4 else (n + 1) + 1):
            ct = constant_term_power(num, (1,) * n, xs, j)
            if j % (n + 1) == 0:
                m = j // (n + 1)
                assert ct == factorial((n + 1) * m) // factorial(m) ** (n + 1), (n, j)
            else:
                assert ct == 0, (n, j)
    print("(1) constant terms of (x_1+...+x_n+1/(x_1...x_n))^j, n<=4: ok")


def check_apery():
    x, y, z = sp.symbols("x y z")
    num = (x + y) * (z + 1) * (x + y + z) * (y + z + 1)
    assert sp.expand(num).subs({x: 1, y: 1, z: 1}) == 36
    vals = []
    for m in range(0, 7):
        ct = constant_term_power(num, (1, 1, 1), (x, y, z), m)
        apery = sum(comb(m, k) ** 2 * comb(m + k, k) ** 2 for k in range(m + 1))
        assert ct == apery, (m, ct, apery)
        vals.append(int(ct))
    print("(2) Apery numbers as constant terms, m<=6: ok ", vals)


def check_torus_integral():
    mp.mp.dps = 25
    s = mp.mpf(1) / 5

    def integrand(a, b):
        x = mp.exp(1j * a)
        y = mp.exp(1j * b)
        L = x + y + 1 / (x * y)
        # dx/x = i da, dy/y = i db
        return (1j) * (1j) / (1 - s * L)

    # periodic analytic integrand: the trapezoidal rule converges geometrically
    N = 200
    h = 2 * mp.pi / N
    tot = mp.mpc(0)
    for i in range(N):
        for j in range(N):
            tot += integrand(i * h, j * h)
    lhs = tot * h * h
    rhs = (2j * mp.pi) ** 2 * mp.nsum(lambda m: mp.factorial(3 * m) / mp.factorial(m) ** 3 * s ** (3 * m), [0, mp.inf])
    assert abs(lhs - rhs) < mp.mpf(10) ** (-18), (lhs, rhs)
    print("(3) torus integral = (2 pi i)^2 * sum (3m)!/(m!)^3 s^(3m) at s=1/5: ok ", mp.nstr(rhs, 15))


def check_gamma():
    mp.mp.dps = 40
    for (a, N) in [(1, 3), (1, 4), (1, 5), (2, 5), (1, 7), (3, 8), (5, 12)]:
        x = mp.mpf(a) / N
        lhs = mp.gamma(x) ** N / mp.gamma(N * x)
        rhs = mp.mpf(1)
        for j in range(1, N):
            rhs *= mp.beta(x, j * x)
        assert abs(lhs / rhs - 1) < mp.mpf(10) ** (-35), (a, N)
    print("(4) Gamma(x)^N / Gamma(Nx) = prod_j B(x, jx): ok")


def check_cone():
    random.seed(1)
    for r in (3, 4, 5):
        for _ in range(20):
            A = sp.Matrix(r, r, lambda i, j: 0)
            for i in range(r):
                for j in range(i, r):
                    A[i, j] = A[j, i] = random.randint(-5, 5)
            if A.det() == 0:
                continue
            # an isotropic vector over C: fix r-1 coordinates, solve for the last
            v = [sp.Integer(random.randint(1, 7)) for _ in range(r - 1)]
            t = sp.symbols("t")
            vec = sp.Matrix(v + [t])
            q = sp.expand((vec.T * A * vec)[0])
            sols = sp.solve(q, t)
            if not sols:
                continue
            p = sp.Matrix(v + [sols[0]])
            grad = 2 * A * p                      # gradient of q at p
            # dropping coordinate i is a local isomorphism on the cone at p
            # exactly when the i-th partial derivative of q does not vanish
            assert all(sp.simplify(g) != 0 for g in grad), (r, A, p)
    print("(5) projections of nondegenerate quadric cones to r-1 coordinates are dominant: ok")


if __name__ == "__main__":
    check_fermat_type()
    check_apery()
    check_torus_integral()
    check_gamma()
    check_cone()
    print("All checks passed. No transcendence assertion was tested.")

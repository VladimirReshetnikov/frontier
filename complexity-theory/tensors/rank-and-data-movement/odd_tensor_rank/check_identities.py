"""Exact checks for The odd-order excess in asymptotic tensor rank.

Run with Python 3 and SymPy. These checks cover algebra and finite examples.
They do not certify the geometric inputs, asymptotic estimates or proofs.
"""
from fractions import Fraction as F
from itertools import combinations
from math import comb

import sympy as sp


def identical(lhs, rhs=0):
    diff = sp.factor(sp.together(lhs - rhs))
    if diff != 0:
        raise AssertionError(diff)


def symbolic_checks():
    u, v, h, P, p, q, r = sp.symbols("u v h P p q r", positive=True)
    D = u + v
    eta = 1 - D
    S = 2 - D
    J = 4 * u * v / D**2

    # The quadratic inequality with Liu's three chosen masses.
    z0 = r * (p - q) / D
    ca, cb = (1 + z0) / 2, (1 - z0) / 2
    slack = (ca + cb + r)**2 - 4 * (ca*cb*D + ca*r*p + cb*r*q)
    identical(slack, eta + r**2 * (1 - (p-q)**2/D) - 2*r*(p+q-1))

    # The ellipse for the unshifted point and its minor semiaxis.
    identical((S**2 - D**2)/4, eta)
    identical(eta * (1 - (u-v)**2/S**2), 4*eta*(u*v + eta)/S**2)
    # Elimination of the longitudinal component of the tangent image.
    z = (P**2 - u**2 - h**2)/(2*u)
    Q2 = v**2 + h**2 - 2*v*z
    identical(Q2, v*D + D*h**2/u - v*P**2/u)
    identical((u/D)*((S-P)**2-Q2), (P-S*u/D)**2 - h**2 + eta*J)
    identical(1 - (u-v)**2/D**2, J)

    # Quadratic completion for the refined odd-order upper bound.
    tau = sp.symbols("tau", positive=True)
    optimum = 5*tau**2 / (16*(1 + tau/(2*sp.sqrt(5))))
    identical(sp.series(optimum, tau, 0, 4).removeO(),
              5*tau**2/16 - sp.sqrt(5)*tau**3/32)

    # Support-vector certificate in a Euclidean triangle.
    a = sp.symbols("a", positive=True)
    alpha = sp.sqrt(1-a**2/4)
    t = a/(2*alpha)
    identical(alpha*(1-t**2)+a*t, 1/alpha)
    identical(sp.series(1/alpha, a, 0, 4).removeO(), 1 + a**2/8)
    k = sp.symbols("k")
    for lam in [sp.Rational(1, 2), sp.Rational(5, 4)]:
        x = (lam+k)/(2*lam)
        identical((1-x)*(lam*x-k), (lam-k)**2/(4*lam))

    # The stationary value of each quadratic in matrix stabilization.
    W, g, B, p0 = sp.symbols("W g B p0", positive=True)
    z = W*sp.sqrt(5)*h/(2*g)
    identical(W*sp.sqrt(5)*h*z-g*z**2, 5*W**2*h**2/(4*g))
    z = sp.sqrt(5)*B/(4*p0)
    identical(-p0*z**2+sp.sqrt(5)*B*z/2, 5*B**2/(16*p0))

    # Exact rectangular formula on the active branch of the correction.
    def rectangular(x, y, z):
        return x+y+((x+y)*z-x*y)**2/(4*x*y*z)
    L = sp.symbols("L", positive=True)
    identical(rectangular(1-a/2, a/2, a/2), 1+a**2/(16*(1-a/2)))
    identical(rectangular(L+1, 1, 1), L+2+1/(4*(L+1)))
    identical(rectangular(sp.Integer(3), 3, 2), 6+sp.Rational(1, 8))
    print("Symbolic identities passed.")


def finite_checks():
    if not __debug__:
        raise RuntimeError("Run without the -O option.")
    # Rational constants in the endpoint and rectangular estimates.
    assert 5*16 < (16-3)**2 and 28**2/2 <= 400
    a = F(3, 20)
    assert 20*a*a < 1
    assert 5*a*a/4 == F(9, 320) < F(1, 32)
    assert 8 > (F(5, 2) + F(1, 4))**2
    # Compare to the two ends of the Liu-Zuiddam curve at t = 1/8.
    def gsquare(x):
        return x**3 * (4-3*x)
    assert gsquare(F(1, 8)) == F(29,4096) < F(1, 100)
    assert gsquare(F(7, 8)) == F(3773,4096) < F(79, 80)**2
    assert F(79,80) == 1 - F(5,4)*F(1,10)**2
    assert 66**8 < 2**49
    # Enumerate every exceptional leg and feasible side for small odd orders.
    for m in range(1, 7):
        k = 2*m + 1
        found = 0
        for j in range(k):
            rest = [i for i in range(k) if i != j]
            for n in range(2*m+1):
                for subset in combinations(rest, n):
                    left = F(len(subset), m)
                    right = F(len(rest)-len(subset), m)
                    if left <= 1 and right <= 1:
                        assert left == right == 1
                        found += 1
        assert found == k*comb(2*m,m)
    # Check the positivity criterion on a grid without floating point.
    # For rational b,c, lambda*tau^2 = 1, test sqrt(b)+sqrt(c)<1.
    count = 0
    for i in range(65):
        for j in range(65):
            b, c = F(i,32), F(j,32)
            t = min(1,max(0,(1-b+c)/2))
            positive = t*(1-t)-b*t-c*(1-t)>0
            roots = (1-b-c>0 and (1-b-c)**2 > 4*b*c)
            assert roots == positive
            count += 1
    print(f"Rational examples, partitions through order 13, and {count} profile tests passed.")


if __name__ == "__main__":
    symbolic_checks()
    finite_checks()

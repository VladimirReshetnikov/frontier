"""Exact spot checks for Square lengths at finite support. Requires SymPy."""
from itertools import product
from sympy import Poly, Rational, expand, symbols

x, y, u, v, z, w, t = symbols("x y u v z w t")


def H(a, b, c):
    return a**4 * b**2 + a**2 * b**4 + c**6 - 3 * a**2 * b**2 * c**2


def identities():
    # X=x^2, Y=y^2.  The third square has real multiplier sqrt(2).
    X, Y = x**2, y**2
    a = X**2 * Y - X * Y**2
    b = X * Y - 1
    assert expand(H(X, Y, 1) - a**2 - b**2 - 2 * (x*y*b)**2) == 0

    # Clear the thirds in the change of rational exponent basis.
    U, V = x**4 * y**2, x**2 * y**4
    assert expand(H(x**3, y**3, 1) - (1 + U**3 + V**3 - 3*U*V)) == 0
    q = 1 + u**2 + v**2 - u - v - u*v
    assert expand(1 + u**3 + v**3 - 3*u*v - (1 + u + v)*q) == 0
    assert q.subs({u: -1, v: 0}) == 3

    # Integral points in the half Newton triangle and coefficient at (2,2).
    pts = [(i, j) for i, j in product(range(3), repeat=2)
           if i+j <= 3 and i <= 2*j and j <= 2*i]
    assert pts == [(0, 0), (1, 1), (1, 2), (2, 1)]
    pairs = [(p, q) for p, q in product(pts, repeat=2)
             if tuple(a+b for a, b in zip(p, q)) == (2, 2)]
    assert pairs == [((1, 1), (1, 1))]
    print("Motzkin identities and half Newton triangle passed")


def obstruction():
    # At the diagonal, substituting (1+t*x)^d etc. has leading jet d^6 H.
    for d in range(1, 13):
        args = [((1+t*a)**d - (1+t*w)**d) for a in (x, y, z)]
        # Each difference vanishes at zero, so higher terms cannot enter degree six.
        assert all(a.subs(t, 0) == 0 for a in args)
        jet = H(*(a.diff(t).subs(t, 0) for a in args))
        assert expand(jet - d**6 * H(x-w, y-w, z-w)) == 0
        assert expand(jet.subs(w, 0) - d**6 * H(x, y, z)) == 0
    assert set(sum(m) for m in Poly(1 + H(x-w, y-w, z-w), x, y, z, w).monoms()) == {0, 6}
    print("Strict obstruction and initial forms for powers 1 through 12 passed")


def orbits():
    # For h=1-X/Y, the factors above h are indexed by j in Z/d.
    # Scale X by a root of order 2d. The index of g becomes 2j+k mod 2d.
    # Conjugation negates the index. Both square roots of the translating
    # scalar must give fixed primes, possibly above the other base factor.
    count = 0
    changed = 0
    for d in range(1, 101):
        for j in range(d):
            for k in ((-2*j) % d, (-2*j) % d + d):
                assert (2*j + 2*k) % (2*d) == (-2*j) % (2*d)
                target = (2*j+k) % (2*d)
                assert target == (-target) % (2*d)
                changed += target == d
                count += 1
    assert changed == count//2
    print(f"Conjugation lift passed for {count} choices, {changed} changing base factor")


def reflection():
    # Two length-three representations of 25 with different constants.
    a = [3, 4, 0]
    b = [0, 0, 5]
    delta = [u-v for u, v in zip(a, b)]
    p = [3+x, 4+y, z]
    coef = Rational(2, sum(d*d for d in delta)) * sum(d*r for d, r in zip(delta, p))
    q = [r-coef*d for r, d in zip(p, delta)]
    assert [r.subs({x: 0, y: 0, z: 0}) for r in q] == b
    assert expand(sum(r*r for r in p) - sum(r*r for r in q)) == 0
    print("Polynomial-vector reflection and constant matching passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so the assertions are enabled")
    identities()
    obstruction()
    orbits()
    reflection()

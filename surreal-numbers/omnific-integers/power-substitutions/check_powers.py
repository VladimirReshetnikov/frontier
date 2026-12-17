"""Finite checks for Power substitutions for nonnegative bivariate polynomials."""
from itertools import combinations, product
from math import comb

from sympy import Poly, Rational, expand, symbols

x, y, t, a, b, c, d, e = symbols("x y t a b c d e")


def check_rectangles():
    g = (t - 1)**2 * (y - 1)**2 + t*y
    for k, h in [(2, g), (4, g*(1 + t**2)*(1 + y**2))]:
        assert expand(t**k*h.subs(t, 1/t) - h) == 0
        assert expand(h.subs({t: y, y: t}, simultaneous=True) - h) == 0
        assert h.subs({t: 0, y: 1}) == 0
    assert expand(g - t*((y-1)**2+y)/2 -
                  ((1-2*t)*(2-t)*(y-1)**2/2 + t*y/2)) == 0
    assert expand(2*((y-1)**2+y) - (1+y**2) - (y-1)**2) == 0


def cross(p, q, r):
    return (q[0]-p[0])*(r[1]-p[1]) - (r[0]-p[0])*(q[1]-p[1])


def hull(points):
    def chain(seq):
        result = []
        for p in seq:
            while len(result) >= 2 and cross(result[-2], result[-1], p) <= 0:
                result.pop()
            result.append(p)
        return result[:-1]
    return chain(points) + chain(reversed(points))


def check_polygons():
    grid = list(product(range(3), repeat=2))
    shapes = {tuple(hull(s)) for n in range(3, 10) for s in combinations(grid, n)}
    shapes = [p for p in shapes if len(p) >= 3]
    no_axis = []
    for p in shapes:
        edges = list(zip(p, p[1:]+p[:1]))
        if not any(x1 == x2 or y1 == y2 for (x1, y1), (x2, y2) in edges):
            no_axis.append(p)
        for u, v in edges:
            if max(abs(u[0]-v[0]), abs(u[1]-v[1])) == 2 and all(
                    (u[i]-v[i]) % 2 == 0 for i in (0, 1)):
                assert max(cross(u, v, r) for r in p) <= 4
    triangle = {(0, 0), (1, 2), (2, 1)}
    expected = {frozenset((abs(i-r), abs(j-s)) for i, j in triangle)
                for r, s in product((0, 2), repeat=2)}
    expected.add(frozenset({(0, 1), (1, 0), (1, 2), (2, 1)}))
    assert set(map(frozenset, no_axis)) == expected
    print(len(shapes), "two-dimensional polygons checked,", len(no_axis), "without axial edges")


def check_small_degree():
    f = (1-x-y)**2 + x*y*(a+b*x+c*y+d*x*y)
    assert f.diff(x).subs({x: 0, y: 1}) == a+c
    assert f.diff(y).subs({x: 1, y: 0}) == a+b
    assert expand(f.subs({b: -a, c: -a}) - (1-x-y+a*x*y/2)**2
                  - (d-a**2/4)*x**2*y**2) == 0
    three = (1-y-x*(1-c*y))**2 + x*y*(a+b*y)
    assert expand(three).coeff(x, 2) == expand((1-c*y)**2)
    assert three.diff(y).subs({x: 1, y: 0}) == a
    assert expand(three.subs(x, 1/c)).coeff(y, 2) == b/c
    assert expand(1+x**4*y**2+x**2*y**4+a*x**2*y**2 -
                  (x**2*y-x*y**2)**2 - 1-2*(x*y)**3-a*(x*y)**2) == 0


def check_gram_pairs():
    for n in range(2, 21):
        lo = [Rational(i*i, n) for i in range(n+1)]
        hi = [2*n+1-r for r in lo]
        for i, j in combinations(range(n+1), 2):
            if j-i < 2:
                continue
            p, q = (i+j)//2, (i+j+1)//2
            assert lo[i]+lo[j] >= lo[p]+lo[q]
            assert hi[i]+hi[j] <= hi[p]+hi[q]
            correction = 2 if p == q else 1
            assert 2*t**(i+j) - correction*(1 if p == q else 2)*t**(p+q) == 0


def check_sextics():
    tri = [(0, 0), (2, 1), (1, 2)]
    pts = [p for p in product(range(3), repeat=2)
           if min(cross(u, v, p) for u, v in zip(tri, tri[1:]+tri[:1])) >= 0]
    assert set(pts) == set(tri) | {(1, 1)}
    assert [(p, q) for p, q in product(pts, repeat=2)
            if (p[0]+q[0], p[1]+q[1]) == (2, 2)] == [((1, 1), (1, 1))]
    m = 1+x**4*y**2+x**2*y**4-3*x**2*y**2
    f = expand(e**6*m.subs({x: (x-1)/e, y: (y-1)/e}) + e**8*(1+x+y)**6)
    assert Poly(f, x, y, e).degree(e) == 8
    assert expand(f.subs({x: 1+e*x, y: 1+e*y})/e**6).subs(e, 0) == m
    for power in range(1, 31):
        u = sum(comb(power, i)*(x/power)**i*e**(i-1) for i in range(1, power+1))
        assert expand((1+e*x/power)**power - 1 - e*u) == 0
        assert u.subs(e, 0) == x


def check_simultaneous():
    from sympy import Matrix, prod
    z, w = symbols("z w")
    # Each symmetric kernel correction kills the diagonal, including mixed terms.
    for i, j in combinations(range(7), 2):
        kernel = (z-w)**2*(z**i*w**j + z**j*w**i)
        assert expand(kernel).subs(w, z).expand() == 0
        assert expand(kernel.subs({z: w, w: z}, simultaneous=True) - kernel) == 0
    # A moving pair of nodes collides at s=1. The individual Hermite
    # coordinates can have poles there, while the cleared tests are polynomial.
    s = symbols("s")
    roots = (s, 1)
    basis = [z**i for i in range(4)]
    jets = Matrix([[p.diff(z, k).subs(z, r) for p in basis]
                   for r in roots for k in range(2)])
    assert expand(jets.det() - (s-1)**4) == 0
    damping = prod((z-r)**2 for r in roots)
    for j in range(9, 13):
        q = Poly(z**j+2*z**3+1, z)
        for k in range(12, 6, -1):
            q -= Poly(q.nth(k)*z**(k-4)*damping, z)
        assert q.degree() <= 6
        assert Poly(z**j+2*z**3+1-q.as_expr(), z).rem(Poly(damping, z)).is_zero
        for r, other in [(s, 1), (1, s)]:
            for k in range(2):
                test = q.as_expr()*(z-r)**k*(z-other)**2
                assert expand(test.diff(z, k).subs(z, r) -
                              (r**j+2*r**3+1)*(r-other)**2) == 0
    # Reduced basis with one admissible coordinate and one obstructed one.
    zero = Matrix([[1, s], [0, 1]])
    infinity = zero*Matrix.diag(s**2, 1/s)
    for a0, a1 in product(range(-2, 3), repeat=2):
        row = Matrix([[0, a0+a1*s]])*zero.inv()
        assert row*infinity == Matrix([[0, (a0+a1*s)/s]])


def check_four_edges():
    from sympy import discriminant
    h = 1-2*x-2*y+5*x*y
    a = e**6+(x-1)**4*(y-1)**2+(x-1)**2*(y-1)**4-3*e**2*(x-1)**2*(y-1)**2
    f = h**2*(a+e**8*(1+x)**6*(1+y)**6)+e**8*x**4*y**4
    assert discriminant(f.subs({e: 1, y: 2}), x) % 5 == 1
    assert h.subs(y, Rational(1, 2)) == x/2
    assert h.subs(y, Rational(2, 5)) == Rational(1, 5)
    assert h.subs(y, (2*x-1)/(5*x-2)).cancel() == 0
    assert h.subs({x: 1, y: 1}) == 2
    for root in [Rational(1, 2), Rational(2, 5)]:
        p = Poly(f.subs(y, root), x)
        assert len(p.terms()) >= 2
    assert set(product((0, 8), repeat=2)) <= set(Poly(f, x, y).monoms())
    assert expand(f.subs({x: y, y: x}, simultaneous=True) - f) == 0


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    check_rectangles()
    check_polygons()
    check_small_degree()
    check_gram_pairs()
    check_sextics()
    check_simultaneous()
    check_four_edges()
    print("All checks passed, including simultaneous corrections and the four-edge family.")

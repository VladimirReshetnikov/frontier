"""Reproducible finite checks for Coloring the surcomplex plane at separated scales.

Requires Python 3 and SymPy. Run with python3 checks.py.
These are finite examples, not a verification of the full theorems.
"""
import itertools
import sympy as sp


def check(condition, name):
    if not condition:
        raise ArithmeticError(name)


def check_rotations():
    a, b, t = sp.symbols("a b t")
    rot = a * (t-b) / (t-a)
    rot_conj = (1/b) * (1/t-1/a) / (1/t-1/b)
    check(sp.cancel(rot * rot_conj - 1) == 0, "rotation norm")
    for m in range(2, 17):
        rhs = sum(a**(m-j) * (t**j - b*t**(j-1)) for j in range(1, m+1))
        check(sp.cancel((t**m-a**m)*rot/a - rhs) == 0, "interpolation")
    print("Rotation norm and interpolation polynomial identities passed for m = 2 through 16.")


def check_evaluation():
    # A particular family with rows in general position. Along a=t+i*t^2,
    # multiplying all entries by conjugate(a) gives 2m polynomials in t.
    # We check every maximal minor in the stated small cases, not all degrees.
    total = 0
    for m in (2, 3, 4):
        rows = []
        for t in range(1, 2*m+3):
            a = sp.Integer(t) + sp.I*t*t
            check(t*t+t**4 > 1, "pole exclusion")
            rows.append([sp.expand(a**j * c) for j in range(m)
                         for c in (sp.conjugate(a), sp.Integer(1))])
        for sub in itertools.combinations(rows, 2*m):
            det = sp.Matrix(sub).det(method="domain-ge")
            check(sp.expand(det) != 0, "rank of an evaluation matrix")
            total += 1
    print(f"All {total} Gaussian-integer maximal minors passed for m = 2, 3, 4.")


def check_lift():
    x, y, u, v, r, s = sp.symbols("x y u v r s")
    J = sp.Matrix([[0,0,0,1],[0,-2,0,0],[0,0,-2,0],[1,0,0,0]])
    def lift(x, y):
        return sp.Matrix([1, x, y, x**2+y**2])
    X, Y = lift(x, y), lift(u, v)
    check(J.det() != 0, "nondegeneracy")
    check(sp.expand((X.T*J*Y)[0] - (x-u)**2-(y-v)**2) == 0, "lift identity")
    P, Q = lift(r, r*r), lift(s**2, s)
    Pjet = sp.Matrix.hstack(P, P.diff(r), P.diff(r, 2))
    Qjet = sp.Matrix.hstack(Q, Q.diff(s), Q.diff(s, 2))
    h = (P.T*J*Q)[0]
    actual = sp.Matrix(3, 3, lambda i, j: sp.diff(h, r, i, s, j))
    check((actual-Pjet.T*J*Qjet).applyfunc(sp.expand) == sp.zeros(3), "jet")
    check(actual.subs({r: 0, s: 1}).rank() >= 2, "jet rank")
    monomial = r**3 * s**5
    test = sp.Matrix(3, 3, lambda i, j: sp.diff(monomial, r, i, s, j))
    check(test.rank() == 1, "monomial rank")
    print("Distance lift, mixed jets and contrasting ranks passed.")


def check_spindle():
    r = sp.symbols("r", real=True)
    c = 1-r*r/6
    s = r/sp.sqrt(3)*sp.sqrt(1-r*r/12)
    R = sp.Matrix([[c, -s], [s, c]])
    check((R.T*R-sp.eye(2)).applyfunc(sp.simplify) == sp.zeros(2), "orthogonality")
    p = sp.Matrix([sp.sqrt(3),0])
    a = sp.Matrix([sp.sqrt(3)/2,sp.Rational(1,2)])
    b = sp.Matrix([sp.sqrt(3)/2,-sp.Rational(1,2)])
    pts = [sp.zeros(2,1), p, a, b, R*p, R*a, R*b]
    edges = [(0,2),(0,3),(1,2),(1,3),(2,3),
             (0,5),(0,6),(4,5),(4,6),(5,6),(1,4)]
    for v,w in edges:
        d = pts[v]-pts[w]
        check(sp.simplify(d.dot(d) - (r*r if (v,w)==(1,4) else 1)) == 0, "bar")
    def colorings(k):
        return sum(all(col[i] != col[j] for i,j in edges)
                   for col in itertools.product(range(k), repeat=len(pts)))
    n3, n4 = colorings(3), colorings(4)
    check(n3 == 0 and n4 > 0, "spindle chromatic number")
    print(f"Spindle passed all {len(edges)} bar identities. Proper assignments with 3 colors = {n3}, with 4 = {n4}.")


def check_table():
    result = []
    d = 6
    for k in range(1, 7):
        q = 247**k
        result.append((k, (1000**k + q-1)//q, d, 7**k))
        d = (1000*d + 246)//247
    check(result == [(1,5,6,7), (2,17,25,49), (3,67,102,343), (4,269,413,2401),
                     (5,1088,1673,16807), (6,4404,6774,117649)], "rounding")
    print("Integer table verified with exact arithmetic.")
    for row in result:
        print(*row)


if __name__ == "__main__":
    print("SymPy", sp.__version__)
    check_rotations()
    check_evaluation()
    check_lift()
    check_spindle()
    check_table()

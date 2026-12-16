"""Optional exact matrix checks for The rank dichotomy for omnific matrix groups.

Run with Python 3 and SymPy (tested with Python 3.12 and SymPy 1.14).
The computations take place in rational function fields over the rationals.
They verify the polynomial identities and the projections of relations used in
the text. They cannot detect errors lying in a central extension's kernel.
"""
from itertools import permutations

import sympy as sp


def check_equal(left, right):
    """Check a rational-function identity by cancellation in every entry."""
    diff = left - right
    entries = list(diff) if isinstance(diff, sp.MatrixBase) else [diff]
    errors = [z for entry in entries if (z := sp.cancel(entry)) != 0]
    if errors:
        raise AssertionError(errors)


def elementary(size, i, j, parameter):
    result = sp.eye(size)
    result[i, j] = parameter
    return result


def upper(value):
    return elementary(2, 0, 1, value)


def lower(value):
    return elementary(2, 1, 0, value)


def commutator(first, second):
    return first * second * first.inv() * second.inv()


def polynomial_family():
    x, y, lam, mu = sp.symbols("X Y lambda mu")
    p = x / y**2
    q = p - lam * x**3 / y
    s = lam * y**3 * x
    z = lam * x**2 * y
    g = sp.Matrix([[1 + z, lam**2 * x**5], [s, 1 - z + z**2]])
    check_equal(upper(p) * lower(s) * upper(-q), g)
    check_equal(g.det(), 1)
    check_equal(g.subs(x, 0), sp.eye(2))
    check_equal(g.trace(), 2 + z**2)
    b, e, c, d = sp.symbols("b e c d")
    a = sp.Matrix([[b, e], [c, d]])
    other = p - mu * x**3 / y
    h = upper(q) * a * upper(-other)
    check_equal(h, sp.Matrix([[b + c*q, e + d*q - b*other - c*q*other],
                              [c, d - c*other]]))
    check_equal(sp.expand(h[0, 0]).coeff(x, 1), c / y**2)
    top = sp.expand(h[0, 1].subs(c, 0))
    check_equal(top.coeff(x, 1), (d - b) / y**2)
    check_equal(top.subs(d, b).coeff(x, 3), b * (mu - lam) / y)
    print("Passed the two-variable family and edge coefficients.")


def coroot_path():
    t, r = sp.symbols("T r")
    def weyl(a):
        return upper(a * t) * lower(-t / a) * upper(a * t)
    path = weyl(r) * weyl(-1)
    check_equal(path.det(), 1)
    check_equal(path.subs(t, 0), sp.eye(2))
    check_equal(path.subs(t, 1), sp.diag(r, 1 / r))
    print("Passed the determinant and the two coroot endpoints.")


def four_index_tests():
    r, s, t, d = sp.symbols("r s t d")
    def root(i, j, a):
        return elementary(4, i, j, a)
    identity = sp.eye(4)
    count = 0
    for i, j, k, l in permutations(range(4)):
        for first, second, third, left, right in [
            (root(i,l,r), root(l,j,s), root(k,l,t), root(i,j,r*s), root(k,j,-s*t)),
            (root(k,j,s), root(i,k,r), root(k,l,t), root(i,j,-r*s), root(i,l,r*t)),
            (root(i,j,r), root(j,k,s), root(k,l,t), root(i,k,r*s), root(j,l,s*t)),
        ]:
            check_equal(commutator(first, third), identity)
            check_equal(commutator(first, second), left)
            check_equal(commutator(second, third), right)
            check_equal(commutator(left, right), identity)
            check_equal(commutator(left, third), commutator(first, right))
        check_equal(commutator(root(i,k,r*s), root(k,l,t)), root(i,l,r*s*t))
        check_equal(commutator(root(k,l,d), root(l,j,s)), root(k,j,d*s))
        check_equal(commutator(root(i,l,d*r) * root(j,l,r), root(l,k,s)),
                    root(i,k,d*r*s) * root(j,k,r*s))
        count += 1
    print(f"Passed the projected commutator identities in {count} index orders.")


if __name__ == "__main__":
    polynomial_family()
    coroot_path()
    four_index_tests()

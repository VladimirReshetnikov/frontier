"""Exact checks of local identities in implicit_periods.tex. Requires SymPy.

No numerical values of a period are used. This does not verify arithmetic
comparison, transcendence, or global geometric arguments.
"""
from math import comb
import sympy as sp


def zero_matrix(M):
    assert all(sp.cancel(v) == 0 for v in M)


def check_path_blocks():
    # The fixed absolute block and two proposed blocks need not commute.
    def mat(name):
        return sp.Matrix(2, 2, sp.symbols(name + '0:4'))

    def col(name):
        return sp.Matrix(sp.symbols(name + '0:2'))

    def block(g, b):
        return g.row_join(b).col_join(sp.Matrix([[0, 0, 1]]))

    O, A, B, dA = map(mat, ['p', 'q', 's', 'd'])
    Lq, Lw, Zq, Zw, dZ, dL = map(col, ['l', 'm', 'z', 'w', 'u', 'v'])
    phi_q = block(O.inv()*A, O.inv()*(Zq-Lq))
    phi_w = block(O.inv()*B, O.inv()*(Zw-Lw))
    centered = block(A.inv()*B, A.inv()*(Zw-Zq-Lw+Lq))
    zero_matrix(phi_q*centered - phi_w)
    tangent = block(O.inv()*dA, O.inv()*(dZ-dL))
    tangent[2, 2] = 0
    left_form = block(A.inv()*dA, A.inv()*(dZ-dL))
    left_form[2, 2] = 0
    zero_matrix(phi_q*left_form - tangent)
    print("Centered comparison and left logarithmic derivative verified in rank two.")


def check_elliptic_correction():
    # y^2=4x^3-g2*x-g3. Work in the two-point coordinate ring.
    x, y, X, Y, g2, g3 = sp.symbols('x y X Y g2 g3')
    eq = lambda a, b: b**2 - 4*a**3 + g2*a + g3
    ideal = sp.groebner([eq(x, y), eq(X, Y)], y, Y, x, X, g2, g3,
                        domain=sp.QQ)

    def zero_on_product(expr):
        num, den = sp.fraction(sp.cancel(expr))
        assert ideal.reduce(sp.expand(den))[1] != 0
        assert ideal.reduce(sp.expand(num))[1] == 0

    def deriv(expr, a, b):
        return b*sp.diff(expr, a)+(6*a**2-g2/2)*sp.diff(expr, b)

    R = (y-Y)/(2*(x-X))
    x_sum = R**2-x-X
    y_sum = 2*R*(x-x_sum)-y
    zero_on_product(eq(x_sum, y_sum))
    for a, b in [(x, y), (X, Y)]:
        zero_on_product(deriv(R, a, b)-(a-x_sum))
        zero_on_product(deriv(x_sum, a, b)-y_sum)
    # Tangent version, with the factor two from differentiating 2u.
    R2 = (6*x**2-g2/2)/(2*y)
    x_double = R2**2-2*x
    zero_on_product(deriv(R2, x, y)-2*(x-x_double))
    print("Weierstrass addition, correction derivatives and duplication verified symbolically.")


def check_contact_counts():
    # Check the exact Hilbert counts at both sides of the truncation threshold.
    tests = 0
    for h in range(1, 17):
        for j in range(1, 81):
            for order in range(1, 21):
                left = comb(j+h-1, h)-comb(max(j-order, 0)+h-1, h)
                bound = order*comb(j+h-2, h-1)
                assert 0 <= left <= bound
                tests += 1
    print(f"Contact dimension bound checked on {tests} integer triples.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without the -O flag so assertions are active.")
    check_path_blocks()
    check_elliptic_correction()
    check_contact_counts()

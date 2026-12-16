#!/usr/bin/env python3
"""Exact algebra checks for the near-spherical motionless-fit construction.

This checks polynomial identities, not the full theorem or historical novelty.
Requires SymPy.  The companion algebra_check.txt is written beside this script.
"""

from pathlib import Path

import sympy as sp


def main():
    x, y, z, p, q, r = sp.symbols("x y z p q r", real=True)
    u, w = sp.Matrix([x, y, z]), sp.Matrix([p, q, r])
    u2, w2 = u.dot(u), w.dot(w)
    sphere, tangent = u2 - 1, u.dot(w)
    g = x**2 * y**2 + y**2 * z**2 + z**2 * x**2
    sphere_basis = sp.groebner([sphere], x, y, z, domain=sp.QQ)
    tangent_basis = sp.groebner(
        [sphere, tangent], x, y, z, p, q, r, domain=sp.QQ
    )

    quartic_difference = g - (1 - x**4 - y**4 - z**4) / 2
    assert sphere_basis.reduce(sp.expand(quartic_difference))[1] == 0
    assert sp.expand(quartic_difference - sphere * (u2 + 1) / 2) == 0

    # For tangent w on the unit sphere:
    # Hess_S(g)[w,w] = Hess_E(g)[w,w] - (u.grad(g)) |w|^2.
    gradient = sp.Matrix([sp.diff(g, coordinate) for coordinate in u])
    assert sp.expand(u.dot(gradient) - 4 * g) == 0
    spherical_form = (w.T * sp.hessian(g, (x, y, z)) * w)[0]
    spherical_form += (g - u.dot(gradient)) * w2
    proposed_form = (2 - 3 * g) * w2 - 6 * sum(
        u[i] ** 2 * w[i] ** 2 for i in range(3)
    )
    difference = sp.expand(spherical_form - proposed_form)
    assert tangent_basis.reduce(difference)[1] == 0
    assert sp.expand(difference - 2 * sphere * w2 - 4 * tangent**2) == 0

    n, k = sp.symbols("n k", integer=True, positive=True)
    eta = sp.symbols("eta", real=True)
    stage_sum = sp.summation(eta * sp.Integer(2) ** (-k), (k, 1, n))
    assert sp.simplify(stage_sum - eta * (1 - sp.Integer(2) ** (-n))) == 0

    report = "\n".join([
        "Exact algebra verification: PASS",
        f"SymPy version: {sp.__version__}",
        "",
        "1. On |u|^2 = 1: g = (1 - sum_i u_i^4)/2.",
        "   Polynomial remainder: 0.",
        "   Exact difference = (|u|^2 - 1)(|u|^2 + 1)/2.",
        "2. Euler identity: u.grad(g) = 4g.",
        "3. On |u|^2 = 1 and u.w = 0:",
        "   (Hess_S g + g I)[w,w] = (2 - 3g)|w|^2",
        "                                      - 6 sum_i u_i^2 w_i^2.",
        "   Polynomial remainder modulo sphere/tangency constraints: 0.",
        "   Unreduced difference = 2(|u|^2 - 1)|w|^2 + 4(u.w)^2.",
        "4. Removed Cantor length through stage n = eta(1 - 2^(-n)).",
        "",
        "Scope: only the displayed algebra identities were checked.",
        "This is not verification of the full theorem or of its novelty.",
        "",
    ])
    Path(__file__).with_name("algebra_check.txt").write_text(report, encoding="utf-8")
    print(report, end="")


if __name__ == "__main__":
    main()

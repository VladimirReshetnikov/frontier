#!/usr/bin/env python3
"""Exact and numerical checks for inverse-coefficient iteration results.

Run: python verify_inverse.py

The exact portion uses only the standard library.  The optional numerical
portion uses mpmath at 140 decimal digits.  These finite checks supplement the
paper's proofs; they are not substitutes for those proofs.
"""

from fractions import Fraction as F
from math import comb, factorial
import json


def trim(p):
    p = list(p)
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p


def add(p, q):
    out = [F(0)] * max(len(p), len(q))
    for j, x in enumerate(p):
        out[j] += x
    for j, x in enumerate(q):
        out[j] += x
    return trim(out)


def scale(p, c):
    return trim([c * x for x in p])


def mul(p, q, degree=None):
    length = len(p) + len(q) - 1
    if degree is not None:
        length = min(length, degree + 1)
    out = [F(0)] * length
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            if i + j < length:
                out[i + j] += x * y
    return trim(out)


def compose(p, q, degree):
    out = [F(0)]
    for x in reversed(p):
        out = add(mul(out, q, degree), [x])
    return out + [F(0)] * (degree + 1 - len(out))


def evaluate(p, x):
    out = x * 0
    for c in reversed(p):
        out = out * x + c
    return out


def cancellation_transform(p):
    out = [F(0)]
    basis = [F(1)]
    for j in range(1, len(p)):
        out = add(out, scale(basis, j * p[j]))
        basis = mul(basis, [F(1), F(-j)])
    return trim(out)


def cayley_integrate(p):
    # Integral of ((1-t)/t)*p(t); p[0]=0 is essential.
    assert p[0] == 0
    out = [F(0)] * (len(p) + 1)
    for j in range(1, len(p)):
        out[j] += p[j] / j
        out[j + 1] -= p[j] / (j + 1)
    return trim(out)


def quadratic_integrate(p):
    # For f(t)=t exp(t^2), integrate (1/t+2t)*p(t).
    assert p[0] == 0
    out = [F(0)] * (len(p) + 2)
    for j in range(1, len(p)):
        out[j] += p[j] / j
        out[j + 2] += 2 * p[j] / (j + 2)
    return trim(out)


def roman(j, k):
    return sum(
        (F((-1) ** (j - v) * comb(j, v), v ** k)
         for v in range(1, j + 1)), F(0)
    ) / factorial(j)


def quadratic_inverse_coefficients(degree):
    # chi=z exp(-chi^2); Lagrange gives only odd coefficients.
    out = [F(0)] * (degree + 1)
    for n in range(1, degree + 1, 2):
        k = (n - 1) // 2
        out[n] = F((-n) ** k, n * factorial(k))
    return out


def exact_checks():
    checked = 0
    degree = 28
    tree = [F(0)] + [F(n ** (n - 1), factorial(n))
                     for n in range(1, degree + 1)]

    # Monomials span each polynomial space. Check Theorem A by direct series
    # composition, independently of its Lagrange-derived formula.
    for j in range(1, 11):
        p = [F(0)] * j + [F(1)]
        coeffs = compose(p, tree, degree)
        q = cancellation_transform(p)
        for n in range(1, degree + 1):
            expected = tree[n] * evaluate(q, F(1, n))
            assert coeffs[n] == expected, (j, n)
            checked += 1

    p = [F(0), F(1)]
    samples = []
    for r in range(13):
        assert len(p) == r + 2
        assert cancellation_transform(p) == [F(0)] * r + [F(1)]
        checked += 1
        for j in range(1, r + 2):
            assert p[j] == roman(j, r + 1 - j), (r, j)
            checked += 1
        coeffs = compose(p, tree, degree)
        for n in range(1, degree + 1):
            assert coeffs[n] == F(n) ** (n - 1 - r) / factorial(n), (r, n)
            checked += 1
        if r <= 4:
            samples.append({"r": r, "coefficients": [str(x) for x in p]})
        p = cayley_integrate(p)

    # An independent symbol, f=t exp(t^2), and a nonspecial observable.
    inverse = quadratic_inverse_coefficients(degree)
    h = [F(0), F(1), F(2), F(0), F(-3)]
    base = compose(h, inverse, degree)
    iterate = list(h)
    for r in range(9):
        coeffs = compose(iterate, inverse, degree)
        for n in range(1, degree + 1):
            assert coeffs[n] == base[n] / n ** r, ("quadratic", r, n)
            checked += 1
        iterate = quadratic_integrate(iterate)

    return {"exact_assertions": checked, "cayley_polynomials": samples}


def numerical_checks():
    try:
        import mpmath as mp
    except ImportError:
        return {"status": "skipped", "reason": "mpmath not installed"}

    mp.mp.dps = 140
    orders = {8, 16, 32, 64, 96}
    points = [("t=2 (outside principal inverse branch)", mp.mpf(2)),
              ("t=2i (|t exp(-t)|=2>1/e)", mp.mpc(0, 2))]
    rows = []
    p = [F(0), F(1)]
    for r in range(max(orders) + 1):
        if r in orders:
            for name, t in points:
                value = mp.mpc(0)
                for c in reversed(p):
                    value = value * t + mp.mpf(c.numerator) / c.denominator
                f = t * mp.exp(-t)
                mode2_error = abs(2 ** r * (value - f) / f ** 2 - 1)
                mode3_error = abs(3 ** r * (value - f - f ** 2 / 2 ** r)
                                  / (mp.mpf(3) * f ** 3 / 2) - 1)
                rows.append({
                    "r": r,
                    "point": name,
                    "absolute_error_to_f": mp.nstr(abs(value - f), 14),
                    "normalized_second_mode_error": mp.nstr(mode2_error, 14),
                    "normalized_third_mode_error": mp.nstr(mode3_error, 14),
                })
                if r == max(orders):
                    assert mode2_error < mp.mpf("1e-15")
                    assert mode3_error < mp.mpf("1e-10")
        p = cayley_integrate(p)
    return {"status": "passed", "precision_digits": mp.mp.dps, "rows": rows}


if __name__ == "__main__":
    print(json.dumps({"exact": exact_checks(),
                      "numerical": numerical_checks()}, indent=2))

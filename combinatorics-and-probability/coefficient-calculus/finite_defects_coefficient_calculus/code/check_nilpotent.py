#!/usr/bin/env python3
"""Independent exact checks for nilpotent inversion and forest formulas.

The scalar oracle uses coefficient recursion in Z[e]/(e^q), not Lagrange
inversion. The coupled oracle uses graded substitution. These finite checks
support, and do not replace, the proofs in the paper.
"""
from math import comb, factorial
from pathlib import Path
import json
import sympy as sp


def add(x, y):
    return tuple(a+b for a, b in zip(x, y))


def scale(x, c):
    return tuple(c*a for a in x)


def mul(x, y):
    q = len(x)
    return tuple(sum(x[j]*y[k-j] for j in range(k+1)) for k in range(q))


def scalar_oracle(q, nmax, b, coeffs):
    zero = (0,)*q
    # powers[j][n] = coefficient of t^n in g^j
    powers = [[zero for _ in range(nmax+1)] for _ in range(q)]
    powers[0][0] = (1,)+(0,)*(q-1)
    for n in range(1, nmax+1):
        value = scale(powers[1][n-1], b)
        if n == 1:
            value = add(value, (0, 1)+(0,)*(q-2))
        for j, c in coeffs.items():
            if j < q:
                value = add(value, scale(powers[j][n-1], c))
        powers[1][n] = value
        for j in range(2, q):
            value = zero
            for k in range(1, n+1):
                value = add(value, mul(powers[1][k], powers[j-1][n-k]))
            powers[j][n] = value
    return powers


def profiles(arities, budget, index=0, values=()):
    if index == len(arities):
        yield dict(zip(arities, values))
        return
    j = arities[index]
    for count in range(budget//(j-1)+1):
        yield from profiles(arities, budget-(j-1)*count, index+1, values+(count,))


def scalar_formula(q, nmax, b, coeffs, roots=1):
    ans = [[0]*q for _ in range(nmax+1)]
    for profile in profiles(sorted(coeffs), q-1-roots):
        leaves = roots+sum((j-1)*v for j, v in profile.items())
        vertices = leaves+sum(profile.values())
        numerator = roots*factorial(vertices-1)
        denominator = factorial(leaves)
        weight = 1
        for j, v in profile.items():
            denominator *= factorial(v)
            weight *= coeffs[j]**v
        assert numerator % denominator == 0
        count = numerator//denominator
        for n in range(vertices, nmax+1):
            ans[n][leaves] += count*weight*comb(n-1, vertices-1)*b**(n-vertices)
    return [tuple(row) for row in ans]


def scalar_checks():
    cases = coefficients = 0
    for q in range(2, 9):
        for arities in [list(range(2, q)), [2], [3], [4], [2, 4], [3, 4]]:
            coeffs = {j: (j % 5)-2 or 3 for j in arities if j < q}
            for b in [-2, 0, 1, 3]:
                powers = scalar_oracle(q, 24, b, coeffs)
                for roots in range(1, q):
                    expected = scalar_formula(q, 24, b, coeffs, roots)
                    assert powers[roots] == expected, (q, b, coeffs, roots)
                    cases += 1
                    coefficients += 25*q
    return {"cases": cases, "integer_coefficient_comparisons": coefficients,
            "nilpotence_indices": [2, 8], "time_degree_max": 24}


def spectrum_checks():
    rows = []
    for q in range(2, 19):
        for roots in range(1, q):
            def exponent(arities):
                return max(roots+sum(j*v for j, v in p.items())
                           for p in profiles(arities, q-1-roots))
            assert exponent([2]) == 2*q-2-roots
            for r in range(2, 7):
                assert exponent([r]) == roots+r*((q-1-roots)//(r-1))
        row = {"q": q}
        for r in [2, 3, 4, 5]:
            arities = list(range(r, q))
            exact = max(1+sum(j*v for j, v in p.items())
                        for p in profiles(arities, q-2))
            closed = 1 if q <= r else q-1+(q-2)//(r-1)
            assert exact == closed
            row[f"minimum_arity_{r}"] = exact
        rows.append(row)
    return rows


def coupled_checks():
    x, y = sp.symbols('x y')
    T = sp.diag(x, y)
    B = sp.Matrix([[0, 1], [1, 0]])
    D = 1-x*y
    C = (sp.eye(2)-T*B).inv()*T
    layers = {1: C*sp.Matrix([1, 2])}
    degrees = []
    # w = T(e(1,2) + B w + (w1*w2+w2^2, w1^2))
    for k in range(2, 5):
        n1 = sum(layers[j][0]*layers[k-j][1]+layers[j][1]*layers[k-j][1]
                 for j in range(1, k))
        n2 = sum(layers[j][0]*layers[k-j][0] for j in range(1, k))
        layers[k] = (C*sp.Matrix([n1, n2])).applyfunc(sp.cancel)
    for k, layer in layers.items():
        for entry in layer:
            numerator = sp.cancel(D**(2*k-1)*entry)
            assert sp.denom(numerator) == 1
            degree = sp.Poly(numerator, x, y).total_degree()
            assert degree <= 2*(2*k-1)
            degrees.append({"forcing_degree": k, "cleared_numerator_degree": degree})
    # Independently reassemble each forcing coefficient of the original equation.
    for k in range(1, 5):
        nonlinear = sp.zeros(2, 1)
        for j in range(1, k):
            nonlinear += sp.Matrix([
                layers[j][0]*layers[k-j][1]+layers[j][1]*layers[k-j][1],
                layers[j][0]*layers[k-j][0]])
        forcing = sp.Matrix([1, 2]) if k == 1 else sp.zeros(2, 1)
        residual = layers[k]-T*(forcing+B*layers[k]+nonlinear)
        assert all(sp.cancel(v) == 0 for v in residual)
    return {"dimension": 2, "forcing_order_checked": 4,
            "determinant": "1-x*y", "degrees": degrees}


def main():
    report = {"status": "passed", "scalar": scalar_checks(),
              "arity_table": spectrum_checks(), "coupled": coupled_checks(),
              "scope": "Finite exact consistency checks; not proof-assistant verification."}
    out = Path(__file__).with_name('nilpotent_check.json')
    out.write_text(json.dumps(report, indent=2)+'\n')
    print(json.dumps({"status": report['status'], "scalar": report['scalar'],
                      "coupled": report['coupled'], "report": out.name}, indent=2))


if __name__ == '__main__':
    main()

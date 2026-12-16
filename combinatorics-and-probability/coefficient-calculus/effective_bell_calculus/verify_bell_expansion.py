#!/usr/bin/env python3
"""Reproduce coefficient checks and numerical illustrations for the Bell section.

Dependencies: sympy, mpmath. Run from any directory. Output files are written
beside this script. The numerical results illustrate, and do not prove, the
uniform asymptotic theorem.
"""
from pathlib import Path
import csv
import json
import math
import mpmath as mp
import sympy as sp

ROOT = Path(__file__).resolve().parent
x, t, u = sp.symbols("x t u")
c = {j: sp.symbols(f"c{j}") for j in range(3, 7)}
checks = 0


def creation_power(p, j):
    for _ in range(j):
        p = sp.expand(x * p - sp.diff(p, x))
    return p


C = [sp.Integer(1)]
for ell in range(1, 5):
    C.append(sp.expand(sum(
        sp.Rational(q, sp.factorial(q + 2)) * c[q + 2]
        * creation_power(C[ell - q], q + 2)
        for q in range(1, ell + 1)) / ell))

P = sum(c[j] * u**j * t**(j - 2) / sp.factorial(j)
        for j in range(3, 7))
expP = sp.series(sp.exp(P), t, 0, 5).removeO().expand()
for ell in range(5):
    p = sp.Poly(expP.coeff(t, ell), u)
    direct = sum(a * sp.hermite_prob(m[0], x) for m, a in p.terms())
    assert sp.expand(C[ell] - direct) == 0
    assert sp.expand(C[ell].subs(x, -x) - (-1)**ell * C[ell]) == 0
    assert sp.degree(C[ell], x) <= 3 * ell
    checks += 3

H = lambda j: sp.hermite_prob(j, x)
manual = {
    1: c[3] * H(3) / 6,
    2: c[4] * H(4) / 24 + c[3]**2 * H(6) / 72,
    3: c[5] * H(5) / 120 + c[3] * c[4] * H(7) / 144
       + c[3]**3 * H(9) / 1296,
    4: c[6] * H(6) / 720
       + (c[3] * c[5] / 720 + c[4]**2 / 1152) * H(8)
       + c[3]**2 * c[4] * H(10) / 1728
       + c[3]**4 * H(12) / 31104,
}
for ell in range(1, 5):
    assert sp.expand(C[ell] - manual[ell]) == 0
    checks += 1

r, n = sp.symbols("r n", positive=True)
k3 = n * (r*r + 3*r + 1)
k4 = n * (r**3 + 6*r*r + 7*r + 1)
A = n * (r + 1)
correction = k4 / (8*A**2) - 5*k3*k3 / (24*A**3)
target = -(2*r**4 + 9*r**3 + 16*r*r + 6*r + 2) / (24*n*(r + 1)**3)
target_stirling = -r*r*(2*r*r + 7*r + 10) / (24*n*(r + 1)**3)
assert sp.simplify(correction - target) == 0
assert sp.simplify(correction + 1 / (12*n) - target_stirling) == 0
checks += 2
assert checks == 21

# Exact Bell integers by the Bell triangle, independent of saddle coefficients.
mp.mp.dps = 70
max_index = 1900
row, bells = [1], [1]
for j in range(1, max_index + 1):
    new_row = [row[-1]]
    for entry in row:
        new_row.append(new_row[-1] + entry)
    row = new_row
    bells.append(row[0])
assert bells[:11] == [1, 1, 2, 5, 15, 52, 203, 877, 4140, 21147, 115975]

# Touchard polynomial coefficients are built from the integer Stirling recurrence.
stirling = [[1]]
for j in range(1, 7):
    previous = stirling[-1]
    current = [0] * (j + 1)
    for a in range(1, j + 1):
        current[a] = (previous[a - 1]
                      + (a * previous[a] if a < len(previous) else 0))
    stirling.append(current)


def touchard(j, rv):
    return sum(stirling[j][a] * rv**a for a in range(j + 1))


evalC = [sp.lambdify((x, c[3], c[4], c[5], c[6]), p, "mpmath") for p in C]
headers = ["n", "h", "x", "epsilon", "normalized_exact"]
headers += [f"signed_residual_M{j}" for j in range(5)]
headers += [f"residual_over_epsilon_power_M{j}" for j in range(5)]
records = []
for nv in [100, 400, 1600]:
    rv = mp.lambertw(nv)
    Av = nv * (1 + rv)
    eps = mp.sqrt(rv / nv)
    cv = [touchard(j, rv) / (rv*(1 + rv))**(mp.mpf(j)/2)
          for j in range(3, 7)]
    for standardized_shift in [-2, -1, 0, 1, 2]:
        h = int(mp.nint(standardized_shift * mp.sqrt(Av)))
        xv = h / mp.sqrt(Av)
        m = nv + h
        log_leading = (mp.loggamma(m + 1) + mp.exp(rv) - 1
                       - m * mp.log(rv) - mp.log(2*mp.pi*Av)/2 - xv*xv/2)
        exact = mp.exp(mp.log(bells[m]) - log_leading)
        partial, residuals = mp.mpf(0), []
        for order in range(5):
            partial += eps**order * evalC[order](xv, *cv)
            residuals.append(exact - partial)
        values = [nv, h, xv, eps, exact]
        values += residuals
        values += [v / eps**(j + 1) for j, v in enumerate(residuals)]
        records.append([str(v) if isinstance(v, int) else mp.nstr(v, 35)
                        for v in values])

with (ROOT / "bell_numerical_checks.csv").open("w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(headers)
    writer.writerows(records)

summary = {
    "exact_symbolic_assertions": checks,
    "exact_initial_Bell_vector_assertions": 1,
    "numerical_parameter_pairs": len(records),
    "truncation_orders_per_pair": 5,
    "numerical_residuals": 5 * len(records),
    "working_decimal_precision": mp.mp.dps,
    "scope": "Numerical illustrations, not a substitute for the analytic proof.",
}
(ROOT / "bell_check_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
print(json.dumps(summary, indent=2))
print("Selected signed normalized residuals after order 2:")
for record in records:
    if record[1] == "0" or int(record[1]) > 0 and abs(float(record[2])) > 1.5:
        print(record[0], record[1], record[7])

#!/usr/bin/env python3
"""Independent exact checks for the Bell-defect and Bell-shape sections.

All algebraic checks use fractions.Fraction. The table evaluates exp only
after exact rational coefficient calculations, using Decimal at 60 digits.
These finite checks support the written proofs; they do not replace them.
Run from any directory; output is written alongside this file.
"""

from decimal import Decimal, localcontext
from fractions import Fraction as F
from itertools import product
from math import comb, factorial
from pathlib import Path
import csv
import json
import random


def falling(a, s):
    if s > a:
        return 0
    ans = 1
    for j in range(s):
        ans *= a - j
    return ans


def rising(n, h):
    ans = 1
    for j in range(h):
        ans *= n + j
    return ans


def partial_bell(n, k, weights):
    """Labelled block-containing-the-first-label recurrence."""
    table = [[F(0) for _ in range(k + 1)] for _ in range(n + 1)]
    table[0][0] = F(1)
    for i in range(1, n + 1):
        for j in range(1, min(i, k) + 1):
            table[i][j] = sum(
                (F(comb(i - 1, r - 1)) * weights(r) * table[i - r][j - 1]
                 for r in range(1, i - j + 2)), F(0)
            )
    return table[n][k]


def parameters(n, a, weights):
    N = n - 2 * a + 1
    beta = {
        r: F(weights(r), factorial(r)) * weights(1) ** (r - 2)
        / (weights(2) / 2) ** (r - 1)
        for r in range(3, a + 2)
    }
    lam = {
        r: beta[r] * F(falling(a, r - 1), rising(N, r - 2))
        for r in beta
    }
    muS = sum(((r - 1) * lam[r] for r in lam), F(0))
    muH = sum(((r - 2) * lam[r] for r in lam), F(0))
    delta = muS * muS / (2 * a) + muH * muH / (2 * N)
    baseline = F(falling(n, 2 * a), factorial(a)) * weights(1) ** (n - 2 * a)
    baseline *= (weights(2) / 2) ** a
    return N, beta, lam, delta, baseline


def admissible(a):
    """All larger-block type vectors, independently of the Bell recurrence."""
    sizes = tuple(range(3, a + 2))

    def rec(i, remaining, prefix):
        if i == len(sizes):
            yield tuple(prefix)
        else:
            s = sizes[i] - 1
            for m in range(remaining // s + 1):
                yield from rec(i + 1, remaining - s * m, prefix + [m])

    yield from rec(0, a, [])


def state_data(a, N, beta, lam, m):
    sizes = tuple(beta)
    S = sum((r - 1) * q for r, q in zip(sizes, m))
    H = sum((r - 2) * q for r, q in zip(sizes, m))
    W = F(falling(a, S), rising(N, H))
    core = W
    poi = F(1)
    for r, q in zip(sizes, m):
        W *= F(rising(N, r - 2), falling(a, r - 1)) ** q
        core *= beta[r] ** q / factorial(q)
        poi *= lam[r] ** q / factorial(q)
    assert core == W * poi
    return S, H, W, core, poi


def exact_checks():
    cases = 0
    pointwise = 0
    moments = 0
    families = [
        lambda r: F(1),
        lambda r: F(factorial(r - 1)),
        lambda r: F(factorial(r)),
        lambda r: F(2 if r == 1 else 3 if r == 2 else (r % 3)),
        lambda r: F(1 if r in (1, 2, 4, 7) else 0),
    ]
    for a in range(1, 7):
        for n in (2 * a, 2 * a + 1, 3 * a + 5):
            for weights in families:
                N, beta, lam, delta, baseline = parameters(n, a, weights)
                states = [state_data(a, N, beta, lam, m) + (m,) for m in admissible(a)]
                R = sum((s[3] for s in states), F(0))
                assert partial_bell(n, n - a, weights) == baseline * R
                if weights(1) == 1 and all(weights(r) == factorial(r) for r in range(1, a + 2)):
                    lah_ratio = F(factorial(n - 1) * factorial(n - 2 * a),
                                  factorial(n - a - 1) * factorial(n - a))
                    assert R == lah_ratio
                for j in product(range(3), repeat=len(beta)):
                    if sum(j) > 2:
                        continue
                    expectation = F(0)
                    for _, _, _, core, _, m in states:
                        fac = 1
                        for q, power in zip(m, j):
                            fac *= falling(q, power)
                        expectation += fac * core / R
                    bound = F(1)
                    for r, power in zip(beta, j):
                        bound *= lam[r] ** power
                    assert expectation <= bound
                    moments += 1
                cases += 1
            N, beta, lam, _, _ = parameters(n, a, families[0])
            for m in product(range(3), repeat=len(beta)):
                S, H, W, _, _ = state_data(a, N, beta, lam, m)
                crossS = S * S - sum((r - 1) ** 2 * q for r, q in zip(beta, m))
                crossH = H * H - sum((r - 2) ** 2 * q for r, q in zip(beta, m))
                cost = F(crossS, 2 * a) + F(crossH, 2 * N)
                assert 0 <= W <= 1
                assert 1 - W <= cost
                for i in range(len(m)):
                    mm = list(m)
                    mm[i] += 1
                    assert state_data(a, N, beta, lam, mm)[2] <= W
                pointwise += 1
    return {"coefficient_cases": cases, "pointwise_weights": pointwise,
            "joint_factorial_moment_checks": moments}


def shape_checks():
    rng = random.Random(20261214)
    checks = 0
    for _ in range(30):
        r = [F(rng.randint(-3, 8), rng.randint(1, 5)) for _ in range(12)]
        p = [F(1)]
        for k in range(11):
            p.append(sum((r[j] * p[k - j] for j in range(k + 1)), F(0)) / (k + 1))
        q = lambda i: F(0) if i == -1 else p[i]
        for m in range(1, 10):
            left = m * (m + 2) * (p[m + 1] ** 2 - p[m] * p[m + 2])
            right = p[m + 1] * (r[0] * p[m] - p[m + 1])
            right += sum((
                (q(m - ell) * q(m - k - 1) - q(m - k) * q(m - ell - 1))
                * (r[k + 1] * r[ell] - r[ell + 1] * r[k])
                for ell in range(1, m + 1) for k in range(ell)), F(0))
            assert left == right
            checks += 1
    for t in (F(1), F(3, 2), F(2), F(5)):
        r = [t / factorial(j) for j in range(31)]
        p = [F(1)]
        for k in range(31):
            p.append(sum((r[j] * p[k - j] for j in range(k + 1)), F(0)) / (k + 1))
        for n in range(1, 31):
            minor = p[n] ** 2 - p[n - 1] * p[n + 1]
            assert minor >= 0
            assert (minor == 0) == (t == 1 and n == 1)
    assert F(1, 2) ** 2 - (F(1, 2) ** 2 + F(1, 2)) / 2 < 0
    return {"hansen_identity_checks": checks, "touchard_minors": 120}


def dec(x):
    return Decimal(x.numerator) / Decimal(x.denominator)


def numerical_table():
    rows = []
    for name, weights in (("set_partitions", lambda r: F(1)),
                          ("permutations", lambda r: F(factorial(r - 1))),
                          ("lah", lambda r: F(factorial(r)))):
        for n, a in ((100, 5), (1000, 10), (1000, 20)):
            N, beta, lam, delta, _ = parameters(n, a, weights)
            states = [state_data(a, N, beta, lam, m) for m in admissible(a)]
            R = sum((s[3] for s in states), F(0))
            Lambda = sum(lam.values(), F(0))
            with localcontext() as ctx:
                ctx.prec = 60
                e_minus = (-dec(Lambda)).exp()
                alpha = dec(R) * e_minus
                mass = sum((dec(s[4]) * e_minus for s in states), Decimal(0))
                tv = (sum((abs(dec(s[3] / R) - dec(s[4]) * e_minus)
                           for s in states), Decimal(0)) + 1 - mass) / 2
                tolerance = Decimal("1e-50")
                assert 0 <= tv <= 1 - alpha + tolerance
                assert 1 - alpha <= dec(delta) + tolerance
                triple = lam.get(3, F(0))
                ratio_triple = dec(R) * (-dec(triple)).exp()
                rows.append({
                    "family": name, "n": n, "a": a,
                    "lambda3": str(+dec(triple)),
                    "Lambda": str(+dec(Lambda)), "delta": str(+dec(delta)),
                    "acceptance": str(+alpha), "TV_full_product": str(+tv),
                    "R_over_exp_lambda3": str(+ratio_triple),
                })
    path = Path(__file__).resolve().parent / "bell_defect_table.csv"
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    return rows


if __name__ == "__main__":
    result = {**exact_checks(), **shape_checks(), "table": numerical_table()}
    output = Path(__file__).resolve().parent / "bell_verification.json"
    output.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({key: value for key, value in result.items() if key != "table"}, indent=2))
    print("All exact checks passed; wrote bell_verification.json and bell_defect_table.csv.")

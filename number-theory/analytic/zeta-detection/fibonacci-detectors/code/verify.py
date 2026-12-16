#!/usr/bin/env python3
"""Exact checks for the Fibonacci zero-multiplicity theorem.

Only Python's standard library is used. No floating-point group or character
calculation enters the checks. Z[omega], omega^2+omega+1=0, is represented by
pairs of integers. The universal proof is in paper.tex; these are checks of
its finite identities and telescoping algebra.
"""

from collections import defaultdict, deque
from decimal import Decimal, localcontext
from fractions import Fraction
from math import comb, factorial
from pathlib import Path
import csv
import json


ONE = (1, 0)
MINUS_ONE = (-1, 0)
OMEGA = (0, 1)


def zadd(x, y):
    return x[0] + y[0], x[1] + y[1]


def zmul(x, y):
    a, b = x
    c, d = y
    return a * c - b * d, a * d + b * c - b * d


def perm(n, *cycles):
    out = list(range(n))
    for cycle in cycles:
        for x, y in zip(cycle, cycle[1:] + cycle[:1]):
            out[x] = y
    return tuple(out)


def compose(p, q):
    return tuple(p[q[i]] for i in range(len(p)))


def cycle_type(p):
    seen = set()
    sizes = []
    for x in range(len(p)):
        if x in seen:
            continue
        y, size = x, 0
        while y not in seen:
            seen.add(y)
            size += 1
            y = p[y]
        sizes.append(size)
    return tuple(sorted(sizes, reverse=True))


def group_with_character(n, generators):
    identity = tuple(range(n))
    values = {identity: ONE}
    queue = deque([identity])
    while queue:
        x = queue.popleft()
        for g, chi_g in generators:
            y = compose(x, g)
            chi_y = zmul(values[x], chi_g)
            if y in values:
                assert values[y] == chi_y, "Inconsistent proposed linear character"
            else:
                values[y] = chi_y
                queue.append(y)
    assert all((n - len(cycle_type(p))) % 2 == 0 for p in values)
    return values


def weighted_counts(group):
    out = defaultdict(lambda: (0, 0))
    for p, chi in group.items():
        typ = cycle_type(p)
        out[typ] = zadd(out[typ], chi)
    rational = {}
    for typ, (a, b) in out.items():
        assert b == 0, "The displayed averaged class counts should be rational"
        if a:
            # All supported S_n classes are nonsplit in A_n. On split classes
            # these inducing characters vanish, so the S_n cycle-index check
            # verifies the identity in A_n as well.
            assert not (all(x % 2 for x in typ) and len(set(typ)) == len(typ))
            rational[typ] = a
    return rational


def normalized_counts(group):
    return {typ: Fraction(value, len(group))
            for typ, value in weighted_counts(group).items()}


def add_scaled(out, row, scalar):
    for typ, value in row.items():
        out[typ] += scalar * value


def verify_identity(label, terms):
    total = defaultdict(Fraction)
    for coefficient, group in terms:
        add_scaled(total, normalized_counts(group), coefficient)
    assert all(value == 0 for value in total.values()), (label, dict(total))
    return {"identity": label, "passed": True,
            "all_arithmetic": "integers and exact rational numbers"}


def printable_counts(group):
    return {" ".join(map(str, typ)): value
            for typ, value in sorted(weighted_counts(group).items(), reverse=True)}


def finite_checks():
    c = perm(5, (0, 1, 2))
    tau = perm(5, (0, 1), (3, 4))
    p_extra = perm(5, (0, 1), (2, 3))
    q0 = group_with_character(5, [(c, ONE)])
    q1 = group_with_character(5, [(c, OMEGA)])
    y = group_with_character(5, [(c, ONE), (tau, MINUS_ONE)])
    p = group_with_character(5, [(c, ONE), (p_extra, ONE)])
    assert [len(x) for x in [q0, q1, y, p]] == [3, 3, 6, 12]
    checks = [verify_identity("2 q_0 - q_1 = Y + 2 P in A_5",
                              [(2, q0), (-1, q1), (-1, y), (-2, p)])]

    c1 = perm(8, (0, 1, 2))
    c2 = perm(8, (3, 4, 5))
    tau1 = perm(8, (0, 1), (6, 7))
    tau2 = perm(8, (3, 4), (6, 7))
    p_extra = perm(8, (0, 1), (2, 6))
    q = [group_with_character(8, [(c1, OMEGA if j else ONE),
                                  (c2, OMEGA if j == 2 else ONE)])
         for j in range(3)]
    b = group_with_character(8, [(c1, ONE), (tau1, ONE),
                                 (c2, ONE), (tau2, MINUS_ONE)])
    p0 = group_with_character(8, [(c1, ONE), (p_extra, ONE), (c2, ONE)])
    p1 = group_with_character(8, [(c1, ONE), (p_extra, ONE), (c2, OMEGA)])
    assert [len(x) for x in q + [b, p0, p1]] == [9, 9, 9, 36, 36, 36]
    checks.append(verify_identity("q_0 + q_1 - q_2 = B + P_0 + 2 P_1 in A_8",
                                  [(1, q[0]), (1, q[1]), (-1, q[2]),
                                   (-1, b), (-1, p0), (-2, p1)]))

    conjugator = perm(8, (6, 3), (7, 4))
    assert compose(compose(conjugator, tau1), conjugator) == compose(tau1, tau2)
    assert compose(tau1, tau2) == compose(tau2, tau1)
    assert compose(c1, tau2) == compose(tau2, c1)
    assert compose(c2, tau1) == compose(tau1, c2)

    a = perm(4, (0, 1), (2, 3))
    b4 = perm(4, (0, 2), (1, 3))
    j2 = group_with_character(4, [(a, ONE)])
    v4 = group_with_character(4, [(a, ONE), (b4, ONE)])
    identity4 = group_with_character(4, [])
    assert len(j2) == 2 and len(v4) == 4
    checks.append(verify_identity("3 Ind_C2 1 - Reg_A4 = 2 Ind_V4 1 in A_4",
                                  [(3, j2), (-1, identity4), (-2, v4)]))
    return checks, {
        "class_heading": "Cycle lengths; fixed points retained",
        "B": printable_counts(b),
        "P_0": printable_counts(p0),
        "P_1": printable_counts(p1),
        "q_0": printable_counts(q[0]),
        "q_1": printable_counts(q[1]),
        "q_2": printable_counts(q[2]),
    }


def fibonacci(limit):
    out = [0, 1]
    while len(out) <= limit:
        out.append(out[-1] + out[-2])
    return out


def uniform_algebra_checks(limit=100):
    fib = fibonacci(3 * limit + 4)
    for r in range(1, limit + 1):
        for k in range(3):
            assert sum(comb(r, j) * 2 ** j * fib[j + k]
                       for j in range(r + 1)) == fib[3 * r + k]
        certificate = [0] * (r + 1)
        certificate[0] = 2 * fib[3 * r]
        certificate[1] = -fib[3 * r]
        coefficients = []
        for i in range(r - 1):
            coeff = sum(comb(r, j) * 2 ** j * fib[j - i - 1]
                        for j in range(i + 2, r + 1))
            assert coeff > 0
            coefficients.append(coeff)
            certificate[i] += coeff
            certificate[i + 1] += coeff
            certificate[i + 2] -= coeff
        target = [-comb(r, j) * 2 ** j for j in range(r + 1)]
        target[0] += fib[3 * r + 2]
        assert certificate == target
        assert 2 * fib[3 * r] + (coefficients[0] if coefficients else 0) == fib[3 * r + 2] - 1
        assert fib[3 * r + 2] <= 5 ** r
        if r >= 2:
            assert fib[3 * r + 2] < 5 ** r
    return fib, {"checked_r": [1, limit],
                 "binomial_fibonacci_k": [0, 1, 2],
                 "all_character_coefficients_match": True,
                 "trivial_character_pole_orders_match": True,
                 "strict_improvement_for_r_at_least_2": True}


def main():
    root = Path(__file__).resolve().parents[1]
    data = root / "data"
    data.mkdir(exist_ok=True)
    finite, counts = finite_checks()
    fib, uniform = uniform_algebra_checks()
    report = {"status": "PASS", "finite_identities": finite,
              "eight_letter_weighted_counts": counts,
              "explicit_even_conjugator_checked": True,
              "uniform_formula_checks": uniform,
              "scope": "Exact computational checks accompany, and do not replace, the uniform proof."}
    (data / "verification.json").write_text(json.dumps(report, indent=2) + "\n")
    with (data / "bounds.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["r", "letters", "H_order", "old_bound", "new_bound", "new_over_old"])
        for r in range(1, 31):
            old, new = 5 ** r, fib[3 * r + 2]
            with localcontext() as ctx:
                ctx.prec = 30
                ratio = str(Decimal(new) / Decimal(old))
            writer.writerow([r, 3 * r + 2, 3 ** r, old, new, ratio])
    print("PASS: three finite group identities, shared-helper conjugator, and all uniform formula coefficients for 1 <= r <= 100.")


if __name__ == "__main__":
    main()

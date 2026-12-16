#!/usr/bin/env python3
"""Independent exact-Bell checks of the local saddle expansion.

The Bell numbers are computed as integers from the Bell triangle, without
using the generating function, saddle equation, or asymptotic formulas.
Evaluation of the latter then uses 80-digit mpmath arithmetic. These are
numerical consistency checks, not a substitute for the uniform proof.

Usage: python3 check_bell_saddle.py [output.json]
Dependency: mpmath >= 1.2.
"""

import json
import math
import sys
from pathlib import Path

import mpmath as mp


def bell_numbers(limit):
    row = [1]
    out = [1]
    for _ in range(1, limit + 1):
        new = [row[-1]]
        for value in row:
            new.append(new[-1] + value)
        row = new
        out.append(new[0])
    return out


def touchard(j, r):
    row = [1]
    for n in range(1, j + 1):
        row = [0] + [
            (row[k - 1] if k - 1 < len(row) else 0)
            + k * (row[k] if k < len(row) else 0)
            for k in range(1, n + 1)
        ]
    return sum(mp.mpf(c) * r**k for k, c in enumerate(row))


def hermite(j, x):
    if j == 0:
        return mp.mpf(1)
    a, b = mp.mpf(1), x
    for k in range(1, j):
        a, b = b, x * b - k * a
    return b


def weighted_multiplicities(total, max_part=None):
    """Yield dictionaries k_a with sum(a*k_a) == total."""
    if total == 0:
        yield {}
        return
    if max_part is None:
        max_part = total
    if max_part <= 0:
        return
    a = min(total, max_part)
    for count in range(total // a + 1):
        for tail in weighted_multiplicities(total - a * count, a - 1):
            if count:
                tail = {**tail, a: count}
            yield tail


def correction(j, x, r):
    if j == 0:
        return mp.mpf(1)
    ans = mp.mpf(0)
    for counts in weighted_multiplicities(j):
        degree, coefficient = 0, mp.mpf(1)
        for a, k in counts.items():
            m = a + 2
            q = touchard(m, r) / (r * (r + 1)) ** (mp.mpf(m) / 2)
            degree += m * k
            coefficient *= q**k / (math.factorial(k) * math.factorial(m) ** k)
        ans += coefficient * hermite(degree, x)
    return ans


def run_checks():
    mp.mp.dps = 80
    parameters = []
    for n in (100, 300, 1000):
        r = mp.lambertw(n)
        variance = n * (1 + r)
        for target in (-2, -1, 0, 1, 2):
            h = int(mp.nint(target * mp.sqrt(variance)))
            parameters.append((n, h, r, variance))
    bells = bell_numbers(max(n + h for n, h, _, _ in parameters))
    assert bells[:11] == [1, 1, 2, 5, 15, 52, 203, 877, 4140, 21147, 115975]

    output = []
    for n, h, r, variance in parameters:
        m = n + h
        x = h / mp.sqrt(variance)
        delta = mp.sqrt(r / n)
        log_exact = (
            mp.log(bells[m]) + m * mp.log(r) - mp.loggamma(m + 1)
            - (mp.exp(r) - 1) + mp.log(2 * mp.pi * variance) / 2
        )
        exact = mp.exp(log_exact)
        approximations = {}
        for order in (0, 1, 2, 3, 4):
            estimate = mp.exp(-x * x / 2) * sum(
                delta**j * correction(j, x, r) for j in range(order + 1)
            )
            approximations[str(order)] = {
                "relative_error": mp.nstr(estimate / exact - 1, 18),
                "normalized_absolute_error": mp.nstr(estimate - exact, 18),
            }
        if h == 0:
            first = delta**2 * correction(2, x, r)
            explicit = -(2 * r**4 + 9 * r**3 + 16 * r**2 + 6 * r + 2) / (
                24 * n * (r + 1) ** 3
            )
            assert abs(first - explicit) < mp.mpf("1e-75")
            assert correction(1, x, r) == correction(3, x, r) == 0
        output.append({
            "n": n, "h": h, "m": m, "x": mp.nstr(x, 18),
            "r": mp.nstr(r, 18), "delta": mp.nstr(delta, 18),
            "exact_normalized_probability": mp.nstr(exact, 24),
            "approximations": approximations,
        })
    return {
        "description": "Exact integer Bell triangle compared with the all-orders saddle formula",
        "arithmetic_precision_decimal_digits": mp.mp.dps,
        "checks": output,
    }


if __name__ == "__main__":
    result = run_checks()
    serialized = json.dumps(result, indent=2) + "\n"
    if len(sys.argv) > 1:
        Path(sys.argv[1]).write_text(serialized)
        print(f"Checked {len(result['checks'])} shifted Bell values; wrote {sys.argv[1]}")
    else:
        print(serialized, end="")

"""Recheck the rational certificate in Section 6 of the adjacent reconstruction.

This independent check needs Python 3.9 or later. It covers the numerical
bounds in Table 1 and the tail estimate, not the analytic covering argument.
"""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path

SCALE = 10**18


def read_table():
    source = Path(__file__).with_name("positive_filters_reconstructed.tex")
    for raw in source.read_text(encoding="utf-8").splitlines():
        if not raw.startswith("$[") or "&" not in raw:
            continue
        interval, *entries = raw[:-2].split("&")
        a, b = map(F, interval.strip()[2:-2].split(","))
        assert len(entries) == 5 and 1 <= a < b
        for q, value in zip((2, 3, 4, 5, 7), entries):
            if value.strip():
                yield a, b, q, F(value.strip()) / 10**8


def scaled_floor(x):
    """Return floor(SCALE / sqrt(x)) without floating point."""
    x = F(x)
    n = isqrt((SCALE**2 * x.denominator) // x.numerator)
    assert n**2 * x <= SCALE**2 < (n + 1)**2 * x
    return n


def verify():
    if not __debug__:
        raise RuntimeError("Use ordinary Python with assertions enabled.")
    rows = list(read_table())
    assert len(rows) == 13
    upper = sum(c * F(q-1, q) * F(scaled_floor(a)+1-scaled_floor(b), SCALE)
                for a, b, q, c in rows)
    assert upper == F(165758761640545436599419853, 700000000000000000000000000)
    assert upper < F("0.236798230916")
    # All densities use half-open intervals, so left endpoints suffice.
    points = {F(1), F(100)} | {h*x for a, b, _, _ in rows
                               for h in range(1, 101) for x in (a, b) if h*x <= 100}
    assert len(points) == 200
    weights = [(a*h, b*h, c*F(scaled_floor(h), SCALE))
               for a, b, q, c in rows for h in range(1, 101) if h % q and a*h <= 100]
    loads = {x: sum(v for u, t, v in weights if u <= x < t) for x in points}
    minimum = min(loads.values())
    assert minimum == F(100000003, 100000000)
    assert loads[F(5, 3)] == minimum

    # The first interval at q=7 alone covers the remainder above 100.
    assert any((a, b, q) == (1, F(5, 4), 7) and c > F(3, 4) for a, b, q, c in rows)
    assert F(3, 4) * (F(6, 35)*10 - F(2, 10)) > 1
    assert sum(F(1, h) for h in range(3, 14, 2)) < 1
    print(f"{len(points)} breakpoints, minimum lower load {minimum}, upper cost {upper}")


if __name__ == "__main__":
    verify()

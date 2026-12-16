#!/usr/bin/env python3
"""Exact algebra for the optimal observation counts and plateau constants.

Fractions verify the simplex identities, zero period means, explicit extremizers
for the stated norm obstruction, and the rational inequalities used to make
every packet center n >= 2 valid. This is not a formal verification of analysis.
"""
from fractions import Fraction as F
from math import factorial
import json


def scale(a, v):
    return tuple(a * x for x in v)


def add(*vectors):
    return tuple(sum(xs, F(0)) for xs in zip(*vectors))


def barycentric(x):
    d = len(x)
    l0 = (1 - sum(x, F(0))) / (d + 1)
    return (l0,) + tuple(v + l0 for v in x)


def maximum_norm(v):
    return max(abs(x) for x in v)


def main():
    rows = []
    for d in range(1, 13):
        zero = (F(0),) * d
        vertices = [(-F(1),) * d]
        vertices += [tuple(F(int(i == j)) for i in range(d)) for j in range(d)]
        for i, v in enumerate(vertices):
            assert barycentric(v) == tuple(F(int(i == j)) for j in range(d + 1))
        assert barycentric(zero) == (F(1, d + 1),) * (d + 1)
        step_integral = scale(F(1, d + 1), add(*vertices))
        assert step_integral == zero

        tau = F(1, d * (d + 1))
        block_integrals = []
        for j in range(1, d + 1):
            out = scale(tau / 2, add(vertices[0], vertices[j]))
            dwell = scale((d - 1) * tau, vertices[j])
            back = out
            block = add(out, dwell, back)
            assert block == add(scale(tau, vertices[0]), scale(d * tau, vertices[j]))
            block_integrals.append(block)
            for theta in (F(0), F(1, 7), F(1, 2), F(6, 7), F(1)):
                x = add(scale(1 - theta, vertices[0]), scale(theta, vertices[j]))
                lam = barycentric(x)
                assert lam[0] == 1 - theta and lam[j] == theta
                assert all(lam[k] == 0 for k in range(1, d + 1) if k != j)
        assert d * ((d + 1) * tau) == 1
        assert add(*block_integrals) == zero

        # The lower bound is attained by a mixture omitting leaf 1.
        gap = F(1, 2 * d - 1)
        weights = [gap, F(0)] + [2 * gap] * (d - 1)
        assert sum(weights, F(0)) == 1
        x = add(*(scale(w, v) for w, v in zip(weights, vertices)))
        assert barycentric(x)[1] == 0
        assert sum(x[1:], F(0)) - d * x[0] == 1
        assert maximum_norm(x) == gap
        if d >= 2:
            # The same extremizer is a mixture of exactly d-1 star-arm points.
            theta = F(2 * (d - 1), 2 * d - 1)
            nodes = [add(scale(1 - theta, vertices[0]), scale(theta, vertices[j]))
                     for j in range(2, d + 1)]
            y = scale(F(1, d - 1), add(*nodes))
            assert y == x
        else:
            assert add(scale(F(1, 2), vertices[0]), scale(F(1, 2), vertices[1])) == zero

        # Omitting the central vertex gives the usual simplex average.
        leaf_average = scale(F(1, d), add(*vertices[1:]))
        assert maximum_norm(leaf_average) == F(1, d) >= gap
        rows.append({"dimension": d, "measurable_nodes": d + 1,
                     "continuous_nodes": d, "obstruction_norm": str(gap),
                     "period_mean": [str(x) for x in add(*block_integrals)]})

    # Exact constants establishing the plateau claim for every n >= 2.
    assert sum(F(1, factorial(k)) for k in range(4)) == F(8, 3)
    q = F(3, 8)
    cross_tail_upper = 10000 * q * (1 + q) / (1 - q) ** 3
    assert cross_tail_upper == 21120
    n2_lower = F(2, 5) * F(64, 3) ** 6
    assert n2_lower > cross_tail_upper
    packet_factor = F(11, 12) * (1 - F(1, 6 * 800 ** 2)) ** 2
    assert packet_factor > F(9, 10)
    assert F(25, 24) / (F(8, 3) - 1) == F(5, 8) < 1

    print(json.dumps({
        "status": "passed", "arithmetic": "exact fractions and integers",
        "dimensions": [1, 12], "rows": rows,
        "plateau_constants": {
            "cross_tail_bound": str(cross_tail_upper),
            "n_2_absorption_lower": str(n2_lower),
            "packet_factor_gt_9_over_10": True,
            "unit_disk_germ_bound_lt_1": True
        },
        "scope": "finite algebra and rational constants; not a formal proof of the analytic theorem"
    }, indent=2))


if __name__ == "__main__":
    main()

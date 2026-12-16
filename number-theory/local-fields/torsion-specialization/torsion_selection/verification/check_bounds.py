#!/usr/bin/env python3
"""Exact finite checks for sharp_torsion_selection.tex.

Python standard library only. Fractions are exact throughout. These finite
experiments test boundary conventions and constructions, not the universal
mathematical theorem. The separate weighted-tree checker is independent.
"""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json


def ceil_q(x):
    return -((-x.numerator) // x.denominator)


def psi_two(x, delta):
    """The paper's potential for residue cardinality 2, evaluated exactly."""
    x, delta = F(x), F(delta)
    assert x >= 0 and delta > 0
    if x <= 2:
        return (1 + x / (2 * delta)) ** 2
    return (delta + 1) * (x + delta - 1) / delta ** 2


def radius(q, h):
    return F(1, (q - 1) * q ** (h - 1))


def capacity(q, h, m):
    """Minimum excess of balanced prefix marks; None denotes infinity."""
    eh = (q - 1) * q ** (h - 1)
    if m == eh:
        return None
    assert 0 <= m < eh
    return F(sum((q - 1) * q ** (j - 1)
                 * (m // ((q - 1) * q ** (j - 1)))
                 for j in range(1, h)), eh)


def potential_checks():
    count = 0
    for length in range(6):
        for old in product([F(0), F(1, 2), F(1)], repeat=length):
            W = sum(old, F(0))
            S = sum((1 - F(1, 2 ** (length + 1 - k))) * w
                    for k, w in enumerate(old, 1))
            assert max(W / 2, W - 1) <= S <= W
            for delta in [F(1, 4), F(1, 2), F(1), F(2), F(5)]:
                for w in [F(0), F(1, 4), F(1, 2), F(3, 4), F(1)]:
                    assert (psi_two(W + w, delta) / psi_two(W, delta)
                            >= 1 + w / (S + delta))
                    count += 1
    jensen = 0
    for delta in [F(1, 4), F(1, 2), F(1), F(2), F(5)]:
        for x, y in product([F(k, 4) for k in range(41)], repeat=2):
            assert psi_two(x, delta) * psi_two(y, delta) <= (
                psi_two((x + y) / 2, delta) ** 2)
            jensen += 1
    return {"potential_increment_cases": count, "two_factor_jensen_cases": jensen}


def member_value_loss(mask, h, a, nodes):
    """Exact signed loss for a polynomial specified by torsion roots.

Thresholds equal the sum of root valuations. None denotes infinite loss.
"""
    value = F(0)
    for idx, (k, b) in enumerate(nodes):
        if not (mask >> idx) & 1:
            continue
        if k < h:
            value += radius(2, h) - radius(2, k)
        elif k == h:
            if b == a:
                return None
            d = abs(a - b)
            ell = 0
            while d % 2 == 0:
                ell += 1
                d //= 2
            value += (2 ** ell - 1) * radius(2, h)
        # Later roots cancel against their threshold contribution.
    return value


def small_packet_checks():
    """All two-member subset-root packets on the first three binary shells."""
    nodes = [(h, a) for h in range(1, 4)
             for a in range(1, 2 ** h, 2)]
    members = range(2 ** len(nodes))
    values = {
        mask: {
            h: [member_value_loss(mask, h, a, nodes)
                for a in range(1, 2 ** h, 2)]
            for h in range(1, 4)
        }
        for mask in members
    }
    costs = {
        mask: {
            H: sum((radius(2, h) for j, (h, _) in enumerate(nodes)
                    if h <= H and (mask >> j) & 1), F(0))
            for H in range(1, 4)
        }
        for mask in members
    }
    total = blocked_prefixes = plateau_cases = 0
    for left, right in product(members, repeat=2):
        for delta in [F(1, 4), F(1, 2), F(1), F(2)]:
            total += 1
            blocked = {}
            for h in range(1, 4):
                pair = zip(values[left][h], values[right][h])
                blocked[h] = all(x is None or y is None
                                 or max(x, F(0)) + max(y, F(0)) > delta
                                 for x, y in pair)
            for H in range(1, 4):
                if all(blocked[h] for h in range(1, H + 1)):
                    B = costs[left][H] + costs[right][H]
                    upper = (delta + 1) * psi_two(B / 2, delta) ** 2
                    assert H <= upper
                    blocked_prefixes += 1
            B = costs[left][3] + costs[right][3]
            Hstar = 1 + B.numerator // B.denominator
            if Hstar <= 3:
                threshold = F(Hstar - 2) + radius(2, Hstar)
                if delta >= threshold:
                    assert not all(blocked[h] for h in range(1, Hstar + 1))
                    plateau_cases += 1
    return {"complete_packet_cases": total, "blocked_prefix_bounds": blocked_prefixes,
            "exact_plateau_cases": plateau_cases}


def lower_construction_checks():
    shell_checks = interval_checks = 0
    # Nonprime residue cardinalities also test the formal-group shell model.
    for q in [2, 3, 4, 5, 8, 9]:
        for delta in [F(1, 4), F(1), F(2), F(4)]:
            a = ceil_q(delta + 3) + 2
            theta = (delta + 3) / (a - 1)
            assert theta < 1
            for length in [1, 2, 4, 8]:
                W = F(0)
                marks = []
                for h in range(a, a + length):
                    eh = (q - 1) * q ** (h - 1)
                    m = ceil_q(theta * eh)
                    S = sum(F(mk) * (radius(q, k) - radius(q, h))
                            for k, mk in marks)
                    E = capacity(q, h, m)
                    assert E is None or E - S > delta
                    W += F(m, eh)
                    marks.append((h, m))
                    shell_checks += 1
                assert W <= theta * length + 1
                interval_checks += 1
    return {"late_block_intervals": interval_checks, "late_block_shells": shell_checks}


def phase_and_example_checks():
    phase = 0
    examples = []
    for n in range(1, 7):
        for B in [64 * n, 100 * n, 1000 * n]:
            c = F(1, 2 * n * (32 * n) ** (n - 1))
            for h0 in [1, 2, 7]:
                C = 1 + (h0 + 1) * (1 + F(2, n)) ** n
                for delta in [F(1), F(B, 32*n), F(B, 16*n),
                              F(B, 8*n), F(B, 2), F(B), F(2*B)]:
                    target = B * (1 + F(B, 1) / delta) ** (n - 1)
                    effective_delta = min(delta, F(B))
                    K = max(F(h0 - 1), effective_delta + 1)
                    U = K * psi_two(F(B, n), effective_delta) ** n + 1
                    assert U <= C * target
                    if delta <= F(B, 16*n):
                        lo = F(B ** n, 2*n) / (4*n*(delta+3)) ** (n-1)
                    else:
                        lo = F(B)
                    assert lo >= c * target
                    phase += 1
    for n, B in [(2, 4), (2, 10), (2, 100), (3, 12), (4, 16)]:
        U = 2 * (F(2*B, n) ** n)
        examples.append({"p": 2, "h0": 1, "delta": 1, "n": n, "B": B,
                         "guaranteed_H": U.numerator // U.denominator + 1})
    return {"uniform_phase_cases": phase, "dyadic_examples": examples}


def main():
    result = {"status": "all exact rational checks passed",
              "scope": "Finite checks support the mathematical proof; no proof-assistant certification."}
    result.update(potential_checks())
    result.update(small_packet_checks())
    result.update(lower_construction_checks())
    result.update(phase_and_example_checks())
    output = Path(__file__).with_name("bounds_results.json")
    output.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()

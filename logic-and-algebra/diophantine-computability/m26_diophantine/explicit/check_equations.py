#!/usr/bin/env python3
"""Check the released quartic files and exercise their mathematical interfaces.

The packed transition identities can be tested on live traces. Pell witnesses
for the enormous powers in a complete M26 trace are not materialized here.
"""
from __future__ import annotations

import json
import math

from generate_equations import HERE, System, as_expr, build, expand, load_machine


def evaluate(residuals, assignment):
    def monomial(term):
        return term[0] * math.prod(assignment[var] for var in term[1:])
    return [sum(monomial(term) for term in residual) for residual in residuals]


def audit_release():
    for name, ranked, expected in [
        ("event_time", False, (463, 320)), ("event_rank_time", True, (623, 429))
    ]:
        raw = (HERE / (name + ".json")).read_bytes()
        data = build(ranked)
        assert raw == (json.dumps(data, separators=(",", ":")) + "\n").encode()
        expanded = expand(data)
        assert (HERE / (name + ".expanded.json")).read_bytes() == (
            json.dumps(expanded, separators=(",", ":")) + "\n").encode()
        terms = expanded["terms"]
        assert len(terms) == (3055 if ranked else 2403)
        assert (min(m[0] for m in terms), max(m[0] for m in terms)) == (-106, 438 if ranked else 260)
        assert max(len(m)-1 for m in terms) == 4
        for trial in range(3):
            values = [(i*i+trial*i+7) % 11 for i in range(len(data["variables"]))]
            assignment = dict(zip(data["variables"], values))
            assert sum(v*v for v in evaluate(data["residuals"], assignment)) == sum(
                c * math.prod(values[i] for i in indices) for c, *indices in terms)
        names = set(data["variables"])
        assert len(names) == len(data["variables"]) == expected[0]
        assert len(data["residuals"]) == expected[1]
        max_degree = 0
        for residual in data["residuals"]:
            for coefficient, *monomial in residual:
                assert isinstance(coefficient, int) and coefficient != 0
                assert set(monomial) <= names and len(monomial) <= 2
                max_degree = max(max_degree, len(monomial))
        assert max_degree == 2
        # Over R, a nonzero real quadratic top-degree form contributes a
        # nonzero nonnegative square; the quartic homogeneous terms cannot cancel.
    print("Verified byte-for-byte regeneration, variable declarations and degrees.")


def audit_power_sample():
    for n in (1, 2):
        s = System()
        s.power("p", as_expr(n), as_expr(0))
        # Two complete small witnesses for the Pell certificate. The indexed
        # Pell solution is (17,1); the subsidiary norm at base 3 uses (17,6).
        tau = 34*n - n*n - 1
        nonzero = {
            "value": 1, "target": n, "w": 2, "a": 17, "tau": tau, "z": 3,
            "x": 17, "y": 1, "u": 17, "h": 1, "s": 17, "r": 1, "b": 17,
            "abase": 15, "bbase": 15, "indexed_ay": 17, "second_ay": 17,
            "third_ay": 17, "b_one_plus": 4, "ysquared": 1, "multiple": 1,
            "diff": 17-n, "target_lt": tau-n-1, "w_base": 2-n, "w_k": 1,
            "wz": 6, "last_ay": 18,
        }
        witness = {key: 0 for key in s.names}
        witness.update({"p_" + key: val for key, val in nonzero.items()})
        assert set(witness) == set(s.names)
        assert all(x >= 0 for x in witness.values())
        assert not any(evaluate(s.residuals, witness))
        witness["p_value"] = 2
        assert any(evaluate(s.residuals, witness))
    print("Verified two small complete Pell gate assignments and invalid perturbations.")


def audit_digit_gadgets():
    for n in range(16):
        base = 2**n + 1
        for k in range(20):
            coef = math.comb(n, k)
            assert (base+1)**n // base**k % base == coef
            assert bool(coef % 2) == (k & ~n == 0)
    for mask in range(160):
        central = math.comb(2*mask, mask)
        assert (central & -central).bit_length() - 1 == mask.bit_count()
    print("Verified binomial digit, Lucas inclusion, and population-count identities on samples.")


def packed(t, entry, table):
    width = 2*t + 3
    center = t + 1
    tape = set()
    q, position = entry, 0
    ones = 0
    arms = {key: 0 for key in table}
    for i in range(t+1):
        offset = i*width + center
        for cell in tape:
            ones |= 1 << (offset + cell)
        read = int(position in tape)
        arms[q, read] |= 1 << (offset + position)
        write, direction, target = table[q, read]
        if write:
            tape.add(position)
        else:
            tape.discard(position)
        position += 1 if direction == "R" else -1
        q = target
    return ones, arms


def packed_constraints(t, ones, arms, entry, table):
    center = t + 1
    width = 2*t + 3
    radix = 1 << width
    limit = radix**(t+1)
    if not 0 <= ones < limit:
        return False
    complement = limit-1-ones
    for (q, read), mask in arms.items():
        source = ones if read else complement
        if not 0 <= mask < limit or mask & ~source:
            return False
    for q in range(26):
        incoming = (1 << center) if q == entry else 0
        for key, (_, direction, target) in table.items():
            if target == q:
                shift = width + (1 if direction == "R" else -1)
                incoming += arms[key] << shift
        if (arms[q, 0] + arms[q, 1] - incoming) % limit:
            return False
    update = sum((write - key[1])*arms[key] for key, (write, _, _) in table.items())
    return (ones-radix*(ones+update)) % limit == 0


def audit_traces():
    entry, table, marked = load_machine()
    found = []
    for t in range(65):
        ones, arms = packed(t, entry, table)
        assert packed_constraints(t, ones, arms, entry, table)
        if arms[marked] >= 1 << ((2*t+3)*t):
            found.append(t)
        assert arms[marked].bit_count() == len(found)
        # Toggle the tape symbol at the head in the initial row.
        assert not packed_constraints(t, ones ^ (1 << (t+1)), arms, entry, table)
    assert found == [11, 15, 55, 59]
    print("Verified 65 packed tableaux and their event counts. Beep times:", found)


if __name__ == "__main__":
    audit_release()
    audit_power_sample()
    audit_digit_gadgets()
    audit_traces()

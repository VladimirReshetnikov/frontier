#!/usr/bin/env python3
"""Exact finite checks for the rectangular fixed-matrix tensor taxonomy.

Run: python taxonomy_check.py
Writes taxonomy_checks.json and taxonomy_checks.txt next to this file.
No asymptotic imported theorem is implemented or tested here.
"""

import itertools
import json
from fractions import Fraction
from pathlib import Path

from model import (Circuit, Field, Ref, active_columns, compile_axes, eye,
                   inverse, matmul, rank, rref, tensor, transpose)


def direction(row, field):
    first = next((x for x in row if x), None)
    if first is None:
        return None
    return tuple(field.mul(x, field.inv(first)) for x in row)


def reduce_rows_and_columns(a, field):
    """Drop zero columns; keep one nonzero projective row representative."""
    columns = [j for j in range(len(a[0])) if any(row[j] for row in a)]
    if not columns:
        raise ValueError("the fixed matrix must be nonzero")
    result = []
    seen = set()
    for row in a:
        reduced = [row[j] for j in columns]
        key = direction(reduced, field)
        if key is not None and key not in seen:
            result.append(reduced)
            seen.add(key)
    return result, columns


def left_inverse(a, field):
    """A left inverse of any full-column-rank rectangular matrix."""
    rows, columns = len(a), len(a[0])
    assert rank(a, field) == columns
    chosen = rref(transpose(a), field)[1]
    square = [a[i][:] for i in chosen]
    sinv = inverse(square, field)
    out = [[field.scalar(0) for _ in range(rows)] for _ in range(columns)]
    for i in range(columns):
        for j, source in enumerate(chosen):
            out[i][source] = sinv[i][j]
    assert matmul(out, a, field) == eye(columns, field)
    return out


def rectangular_rank_factor(b, field):
    """B=U V, D U=I, V E=I; choose an identity adapter at a full-rank side."""
    d, a = len(b), len(b[0])
    r = rank(b, field)
    if a == r:
        # When a=d=r this is the residual invertible case, not an easy case.
        u, v = b, eye(r, field)
    elif d == r:
        u, v = eye(r, field), b
    else:
        columns = rref(b, field)[1]
        u = [[row[j] for j in columns] for row in b]
        v = matmul(left_inverse(u, field), b, field)
    left = left_inverse(u, field)
    right = transpose(left_inverse(transpose(v), field))
    assert matmul(u, v, field) == b
    assert matmul(left, u, field) == eye(r, field)
    assert matmul(v, right, field) == eye(r, field)
    assert matmul(matmul(left, b, field), right, field) == eye(r, field)
    return u, v, left, right


def compile_rectangular_power(b, power, field):
    """Apply V on every axis, then U on every axis in reverse order."""
    d, a = len(b), len(b[0])
    u, v, left, right = rectangular_rank_factor(b, field)
    r = len(v)
    compression, dims = compile_axes([a] * power,
                                     [(i, v) for i in range(power)], field)
    comp_size = compression.size
    refs = compression.outputs
    for i in reversed(range(power)):
        refs, dims = compression.apply_axis(refs, dims, i, u)
    compression.outputs = refs
    exp_size = compression.size - comp_size
    assert dims == [d] * power
    if max(a, d) > r:
        comp_bound = (Fraction(r * (a - 1), a - r) * (a ** power - r ** power)
                      if a > r else Fraction(0))
        exp_bound = (Fraction(d * (r - 1), d - r) * (d ** power - r ** power)
                     if d > r else Fraction(0))
        assert comp_bound.denominator == exp_bound.denominator == 1
        assert comp_size <= comp_bound
        assert exp_size <= exp_bound
    else:
        # The elementary O(h^power) claim does not apply to invertible cores.
        comp_bound = exp_bound = None
    return compression, {"compression": comp_size, "expansion": exp_size,
                         "compression_bound": int(comp_bound) if comp_bound is not None else None,
                         "expansion_bound": int(exp_bound) if exp_bound is not None else None}, left, right


def lift_to_original(reduced_circuit, original_matrix, active_indices):
    """Undo row repetition and zero-column deletion with no additional gates."""
    field = reduced_circuit.field
    reduced_matrix = reduced_circuit.matrix()
    assert len(active_indices) == reduced_circuit.ninputs
    result = Circuit(len(original_matrix[0]), field)
    wires = [j for j in active_indices]
    for gate in reduced_circuit.gates:
        ref = result.gate(wires[gate.left], wires[gate.right],
                          gate.left_coefficient, gate.right_coefficient)
        wires.append(ref.wire)
    lookup = {}
    for i, row in enumerate(reduced_matrix):
        key = direction(row, field)
        assert key is not None
        first = next(x for x in row if x)
        lookup[key] = (i, first)
    outputs = []
    for row in original_matrix:
        restricted = [row[j] for j in active_indices]
        key = direction(restricted, field)
        if key is None:
            outputs.append(Ref(None, field.scalar(0)))
            continue
        i, representative_first = lookup[key]
        first = next(x for x in restricted if x)
        ratio = field.mul(first, field.inv(representative_first))
        old_ref = reduced_circuit.outputs[i]
        outputs.append(Ref(wires[old_ref.wire], field.mul(ratio, old_ref.coefficient)))
    result.outputs = outputs
    assert result.size == reduced_circuit.size
    return result


REPORT = {
    "status": "running",
    "scope": "exact finite algebraic checks of the elementary rectangular reduction",
    "external_invertible_lower_bounds": "not implemented or verified by this program",
    "checks": {}, "examples": []}


def verify(a, power, field, label=None):
    b, base_active_indices = reduce_rows_and_columns(a, field)
    a_count, d, r = len(b[0]), len(b), rank(b, field)
    h = max(a_count, d)
    assert active_columns(b) == a_count
    assert len({direction(row, field) for row in b}) == d
    assert rank(a, field) == r
    original_power = tensor([a] * power, field)
    reduced_power = tensor([b] * power, field)
    assert active_columns(original_power) == a_count ** power
    assert active_columns(reduced_power) == a_count ** power
    original_classes = {direction(row, field) for row in original_power}
    original_classes.discard(None)
    reduced_classes = {direction(row, field) for row in reduced_power}
    assert len(original_classes) == len(reduced_classes) == d ** power
    assert rank(original_power, field) == rank(reduced_power, field) == r ** power
    compiled, costs, left, right = compile_rectangular_power(b, power, field)
    assert compiled.matrix() == reduced_power
    assert compiled.size >= a_count ** power - r ** power
    assert compiled.size >= d ** power - a_count ** power
    assert compiled.size * 2 >= h ** power - r ** power
    left_power, right_power = tensor([left] * power, field), tensor([right] * power, field)
    assert matmul(matmul(left_power, reduced_power, field), right_power, field) == eye(r ** power, field)
    active_indices = [j for j in range(len(original_power[0]))
                      if any(row[j] for row in original_power)]
    lifted = lift_to_original(compiled, original_power, active_indices)
    assert lifted.matrix() == original_power
    assert lifted.size == compiled.size
    if label is not None:
        monomial = (a_count == d == r and
                    all(sum(bool(x) for x in row) == 1 for row in b))
        if monomial:
            assert compiled.size == 0
        REPORT["examples"].append({
            "label": label, "field": "Q" if field.p is None else f"F_{field.p}",
            "original_shape": [len(a), len(a[0])],
            "a_active_columns": a_count, "d_row_directions": d,
            "rank": r, "h": h, "power": power,
            "case": "elementary exponential-base case" if h > r else
                    "zero-gate monomial core" if monomial else "invertible nonmonomial core",
            "original_power_shape": [len(original_power), len(original_power[0])],
            "reduced_power_shape": [len(reduced_power), len(reduced_power[0])],
            "compiled_gates": compiled.size, "costs": costs})


def main():
    total = 0
    field = Field(2)
    for rows in range(1, 4):
        for columns in range(1, 4):
            for entries in itertools.product(range(2), repeat=rows * columns):
                if not any(entries):
                    continue
                a = field.matrix([entries[i:i + columns]
                                  for i in range(0, len(entries), columns)])
                verify(a, 2, field)
                total += 1
    assert total == 673
    REPORT["checks"]["exhaustive_F2_nonzero_matrices_up_to_3_by_3"] = total
    total = 0
    field = Field(3)
    for entries in itertools.product(range(3), repeat=4):
        if any(entries):
            verify(field.matrix([entries[:2], entries[2:]]), 2, field)
            total += 1
    assert total == 80
    REPORT["checks"]["exhaustive_F3_nonzero_2_by_2_matrices"] = total

    examples = [
        ("wide-full-row-rank", [[1, 0, 1], [0, 1, 1]]),
        ("tall-full-column-rank", [[1, 0], [0, 1], [1, 1]]),
        ("both-sides-strict", [[1, 0, 1, 1], [0, 1, 1, 2], [1, 1, 2, 3]]),
        ("rank-one-with-zero-row-column-and-clones", [[1, 2, 0], [2, 4, 0], [0, 0, 0]]),
        ("one-active-column-free-outputs", [[0, 1, 0], [0, 2, 0], [0, -3, 0]]),
        ("square-invertible-core", [[1, 1], [1, -1]]),
        ("singular-square-with-hard-reduced-core", [[1, 1, 0, 0], [1, -1, 0, 0],
                                                   [2, 2, 0, 0], [0, 0, 0, 0]]),
        ("monomial-core-with-redundancies", [[2, 0, 0], [0, 3, 0], [4, 0, 0], [0, 0, 0]]),
        ("fractional-proportional-rows", [[Fraction(1, 2), Fraction(1, 3), 0],
                                        [Fraction(3, 2), 1, 0], [1, 0, 0]])]
    field = Field()
    total = 0
    for label, raw in examples:
        for power in [1, 2, 3]:
            verify(field.matrix(raw), power, field, label)
            total += 1
    REPORT["checks"]["rational_examples_powers_one_through_three"] = total
    REPORT["checks"]["identities_per_case"] = [
        "active columns multiply", "projective nonzero row classes multiply",
        "ranks multiply", "rectangular rank factorization and inverse adapters",
        "axis compiler equals dense tensor power", "geometric adapter gate bounds when h>r",
        "both elementary lower bounds", "row/column reduction lifts without additional gates"]
    REPORT["status"] = "passed"
    destination = Path(__file__).resolve().parent
    (destination / "taxonomy_checks.json").write_text(json.dumps(REPORT, indent=2) + "\n")
    lines = ["All rectangular taxonomy checks passed.",
             "Exact fractions and prime fields; no external lower-bound replay.",
             "All claims concern the model with free scaled output readouts."]
    lines.extend(f"{key}: {json.dumps(value)}" for key, value in REPORT["checks"].items())
    (destination / "taxonomy_checks.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Deterministic exact arithmetic checks; writes checks.json and checks.txt."""

import itertools
import json
import random
from fractions import Fraction
from math import prod
from pathlib import Path

from model import (Circuit, Field, Ref, RankFactor, active_columns,
                   compile_adapters, compile_transform, compile_projective_lift,
                   delete_input, projective_column_classes, eye, finite_fourier,
                   inverse, kron, matmul, optimal_order, rank, rank_factor,
                   schedule_bound, schedule_key, tensor)


REPORT = {"status": "running", "seed": 20261213,
          "arithmetic": "exact fractions and exact prime-field arithmetic",
          "scope": "finite algebraic verification, not the imported fast Fourier algorithm",
          "checks": {}, "examples": []}


def check_factor(f, field):
    identity = eye(f.r, field)
    assert matmul(f.B, f.C, field) == f.A
    assert matmul(f.D, f.B, field) == identity
    assert matmul(f.C, f.E, field) == identity
    assert matmul(matmul(f.D, f.A, field), f.E, field) == identity
    assert rank(f.A, field) == f.r


def check_case(matrices, core, field, label, keep=False):
    factors = [rank_factor(a, field) for a in matrices]
    assert all(1 <= f.r < f.q and active_columns(f.A) == f.q for f in factors)
    assert active_columns(core) == len(core)
    for f in factors:
        check_factor(f, field)
    pairs = [(f.q, f.r) for f in factors]
    order = optimal_order(pairs)
    bound = schedule_bound(pairs, len(core), order)
    circuit, stages = compile_transform(factors, core, order, field)
    target = tensor(matrices + [core], field)
    assert circuit.matrix() == target
    assert stages["compression"] <= bound["compression"]
    assert stages["expansion"] <= bound["expansion"]
    assert sum(stages.values()) == circuit.size
    e, d = compile_adapters(factors, len(core), order, field)
    assert e.size + d.size <= bound["total"]
    j = prod(f.r for f in factors)
    expected_batch = kron(eye(j, field), core, field)
    actual_batch = matmul(matmul(d.matrix(), target, field), e.matrix(), field)
    assert actual_batch == expected_batch
    actual_rank = rank(target, field)
    assert actual_rank == j * rank(core, field)
    assert circuit.size >= active_columns(target) - actual_rank
    b = max(f.r for f in factors)
    assert bound["total"] <= (2 * b * b - 1) * (bound["N"] - bound["R"])
    if keep:
        REPORT["examples"].append({
            "label": label, "field": "Q" if field.p is None else f"F_{field.p}",
            "local_shapes_and_ranks": pairs, "core_order": len(core),
            "core_rank": rank(core, field), "order": order, "bound": bound,
            "actual_gates": circuit.size, "actual_stages": stages,
            "reverse_adapter_gates": e.size + d.size,
            "target_rank": actual_rank})


def random_factor(q, r, field, rng):
    """Generate a rank-r matrix with no zero columns by an explicit factorization."""
    while True:
        raw_b = [[rng.randrange(-3, 4) for _ in range(r)] for _ in range(q)]
        raw_c = [[rng.randrange(-3, 4) for _ in range(q)] for _ in range(r)]
        b, c = field.matrix(raw_b), field.matrix(raw_c)
        if rank(b, field) == r and rank(c, field) == r:
            a = matmul(b, c, field)
            if active_columns(a) == q:
                return a


def exhaustive_rank_one():
    field = Field(3)
    matrices = []
    for entries in itertools.product(range(3), repeat=4):
        a = field.matrix([entries[:2], entries[2:]])
        if rank(a, field) == 1:
            check_factor(rank_factor(a, field), field)
            if active_columns(a) == 2:
                matrices.append(a)
    assert len(matrices) == 16
    core = finite_fourier(2, field)
    cases = 0
    for i, a in enumerate(matrices):
        check_case([a], core, field, f"exhaustive-single-{i}")
        cases += 1
    for i, a in enumerate(matrices):
        for j, b in enumerate(matrices):
            check_case([a, b], core, field, f"exhaustive-pair-{i}-{j}")
            cases += 1
    REPORT["checks"]["exhaustive_F3_rank_one"] = {
        "all_2x2_matrices_examined": 81,
        "nonzero_rank_one_matrices": 32,
        "rank_one_nozero_column_matrices": len(matrices),
        "compiled_tensor_cases": cases}


def varied_cases(rng):
    count = 0
    for field, core_n in [(Field(5), 4), (Field(7), 3), (Field(13), 4),
                           (Field(3), 2), (Field(), 2)]:
        for pairs in [[(3, 2)], [(4, 3)], [(7, 2)], [(3, 2), (4, 1)],
                      [(2, 1), (3, 2), (3, 1)]]:
            matrices = [random_factor(q, r, field, rng) for q, r in pairs]
            if field.p:
                core = finite_fourier(core_n, field)
                inv_core = finite_fourier(core_n, field, True)
                assert matmul(core, inv_core, field) == eye(core_n, field)
            else:
                core = field.matrix([[1, 1], [1, -1]])
            check_case(matrices, core, field, f"varied-{count}", keep=True)
            count += 1
        # The arbitrary-core theorem also permits a singular core.
        matrices = [random_factor(3, 2, field, rng), random_factor(4, 1, field, rng)]
        singular_core = field.matrix([[1, 2], [2, 4]])
        # In F_2 this example would have a zero column; no F_2 case is used here.
        check_case(matrices, singular_core, field, f"singular-core-{count}", keep=True)
        count += 1
    field = Field(3)
    walsh4 = kron(finite_fourier(2, field), finite_fourier(2, field), field)
    a = random_factor(3, 2, field, rng)
    check_case([a], walsh4, field, "noncyclic-Walsh-four", keep=True)
    count += 1
    # A factor with a zero row remains admissible when no column is zero.
    a = Field().matrix([[1, 1, 1], [0, 1, 1], [0, 0, 0]])
    check_case([a], Field().matrix([[1, 1], [1, -1]]), Field(),
               "zero-row-is-permitted", keep=True)
    count += 1
    REPORT["checks"]["varied_exact_tensor_cases"] = count


def schedule_checks(rng):
    cases = 0
    permutations = 0
    samples = [[(3, 2), (4, 1), (5, 3)], [(2, 1), (3, 2), (4, 3), (5, 4)],
               [(20, 2), (3, 2), (100, 1)], [(3, 2), (3, 2), (2, 1)]]
    for _ in range(100):
        length = rng.randrange(1, 7)
        pairs = []
        for _ in range(length):
            r = rng.randrange(1, 6)
            pairs.append((rng.randrange(r + 1, r + 15), r))
        samples.append(pairs)
    for pairs in samples:
        n = rng.randrange(1, 8)
        chosen = optimal_order(pairs)
        best = schedule_bound(pairs, n, chosen)["total"]
        b = max(r for _, r in pairs)
        for perm in itertools.permutations(range(len(pairs))):
            value = schedule_bound(pairs, n, perm)
            assert best <= value["total"]
            assert value["total"] <= (2 * b * b - 1) * (value["N"] - value["R"])
            permutations += 1
        for a, bpair in itertools.product(pairs, repeat=2):
            rho_a, rho_b = Fraction(a[1], a[0]), Fraction(bpair[1], bpair[0])
            w_a = 2 * a[1] - 1 - rho_a
            w_b = 2 * bpair[1] - 1 - rho_b
            diff = w_a + rho_a * w_b - w_b - rho_b * w_a
            expected = (1 - rho_a) * (1 - rho_b) * (schedule_key(a) - schedule_key(bpair))
            assert diff == expected
        cases += 1
    REPORT["checks"]["schedule_optimization"] = {
        "profiles": cases, "permutations_checked": permutations,
        "pairwise_identity": "exact rational equality"}


def random_support_checks(rng):
    count = 0
    elimination_count = 0
    min_slack = None
    for field in [Field(2), Field(3), Field(5), Field()]:
        for _ in range(500):
            n = rng.randrange(1, 10)
            c = Circuit(n, field)
            for _ in range(rng.randrange(0, 18)):
                limit = n + c.size
                c.gate(rng.randrange(limit), rng.randrange(limit),
                       rng.randrange(-2, 3), rng.randrange(-2, 3))
            outputs = []
            for _ in range(rng.randrange(1, 13)):
                if rng.randrange(5) == 0:
                    outputs.append(Ref(None, field.scalar(0)))
                else:
                    outputs.append(Ref(rng.randrange(n + c.size),
                                       field.scalar(rng.randrange(-2, 3))))
            c.outputs = outputs
            a = c.matrix()
            slack = c.size - (active_columns(a) - rank(a, field))
            assert slack >= 0
            for group in projective_column_classes(a, field):
                if len(group) > 1:
                    deleted = group[-1]
                    simplified = delete_input(c, deleted)
                    assert simplified.size <= c.size - 1
                    assert simplified.matrix() == [row[:deleted] + row[deleted + 1:] for row in a]
                    elimination_count += 1
            min_slack = slack if min_slack is None else min(min_slack, slack)
            count += 1
    # The bound is tight for a single sum of all a inputs.
    for n in range(1, 21):
        field = Field()
        c = Circuit(n, field)
        c.outputs = [c.combine(c.outputs, [1] * n)]
        assert c.size == n - 1
        assert active_columns(c.matrix()) - rank(c.matrix(), field) == c.size
    REPORT["checks"]["active_columns_minus_rank"] = {
        "random_circuits": count, "minimum_slack": min_slack,
        "tight_sum_examples": 20,
        "exact_redundant_column_gate_eliminations": elimination_count}


def f2_minimum_table(n):
    """Exhaustively enumerate all useful XOR-circuit wire sets for n<=3."""
    start = frozenset([0] + [1 << i for i in range(n)])
    states = {start: 0}
    todo = [start]
    for state in todo:
        for u in state:
            for v in state:
                w = u ^ v
                if w not in state:
                    extended = state | {w}
                    if extended not in states:
                        states[extended] = states[state] + 1
                        todo.append(extended)
    minima = {}
    for mask in range(1 << (1 << n)):
        required = {i for i in range(1 << n) if mask >> i & 1}
        minima[mask] = min(cost for state, cost in states.items() if required <= state)
    return minima


def exact_projective_identity():
    field = Field(2)
    tables = {n: f2_minimum_table(n) for n in range(4)}

    def minimum(matrix, n):
        mask = 0
        for row in matrix:
            form = sum(int(x) << j for j, x in enumerate(row))
            mask |= 1 << form
        return tables[n][mask]

    count = 0
    for entries in itertools.product(range(2), repeat=12):
        matrix = [list(entries[i:i + 3]) for i in range(0, 12, 3)]
        classes = projective_column_classes(matrix, field)
        reps = [group[0] for group in classes]
        reduced = [[row[j] for j in reps] for row in matrix]
        assert minimum(matrix, 3) == active_columns(matrix) - len(reps) + minimum(reduced, len(reps))
        count += 1
    REPORT["checks"]["exact_projective_complexity_identity"] = {
        "all_F2_4_by_3_matrices": count,
        "minimum_complexities": "exhaustive breadth-first XOR-circuit search, n<=3"}

    # Direct sums of full-support rank-one blocks, with a Fourier core.
    field = Field(7)
    a = field.matrix([[1, 2, 0], [2, 4, 0], [0, 0, 3]])
    b = field.matrix([[1, 2, 0, 0], [3, 6, 0, 0],
                      [0, 0, 2, 3], [0, 0, 4, 6]])
    core = finite_fourier(3, field)
    target = tensor([a, b, core], field)
    lifted, costs = compile_projective_lift(target, field)
    core_circuit, _ = compile_projective_lift(core, field)
    assert lifted.matrix() == target
    n_full = 3 * 4 * 3
    j = rank(a, field) * rank(b, field)
    r_full = 3 * j
    assert costs["aggregation"] == n_full - r_full
    assert costs["reduced"] == j * core_circuit.size
    assert lifted.size == n_full - r_full + j * core_circuit.size
    REPORT["checks"]["block_rank_one_exact_lift"] = {
        "N": n_full, "R": r_full, "J": j,
        "reference_core_gates": core_circuit.size,
        "compiled_lift_gates": lifted.size, "stages": costs}


def missing_hypothesis_counterexample():
    field = Field()
    a = field.matrix([[1, 0], [0, 0]])
    # A^tensor t has only one active column and one nonzero output; zero gates.
    values = []
    for t in range(1, 7):
        target = tensor([a] * t, field)
        c = Circuit(2 ** t, field)
        c.outputs = [Ref(0, Fraction(1))] + [Ref(None, Fraction(0))] * (2 ** t - 1)
        assert c.matrix() == target and c.size == 0
        values.append({"tensor_power": t, "dimension": 2 ** t,
                       "rank": 1, "active_columns": 1, "gates": 0})
    REPORT["checks"]["nozero_column_hypothesis_counterexamples"] = values


def exact_shape_cost():
    # Supply deliberately dense rank factors, to realize the shape-based count.
    field = Field()
    b = field.matrix([[1, 1], [1, 2], [1, 3]])
    c = field.matrix([[1, 2, 3], [2, 3, 5]])
    a = matmul(b, c, field)
    binv = inverse([b[0], b[1]], field)
    d = [row + [field.scalar(0)] for row in binv]
    cinv = inverse([[row[0], row[1]] for row in c], field)
    e = cinv + [[field.scalar(0), field.scalar(0)]]
    f = RankFactor(a, b, c, d, e)
    check_factor(f, field)
    core = eye(2, field)
    circuit, stages = compile_transform([f, f], core, [0, 1], field)
    assert circuit.matrix() == tensor([a, a, core], field)
    bound = schedule_bound([(3, 2), (3, 2)], 2, [0, 1])
    assert stages["compression"] + stages["expansion"] == bound["total"]
    assert stages["core"] == 0
    REPORT["checks"]["shape_bound_attained_by_dense_supplied_factors"] = {
        "bound": bound, "actual_stages": stages}


def main():
    rng = random.Random(REPORT["seed"])
    exhaustive_rank_one()
    varied_cases(rng)
    schedule_checks(rng)
    random_support_checks(rng)
    exact_projective_identity()
    missing_hypothesis_counterexample()
    exact_shape_cost()
    REPORT["status"] = "passed"
    destination = Path(__file__).resolve().parent
    (destination / "checks.json").write_text(json.dumps(REPORT, indent=2) + "\n")
    lines = ["All exact checks passed.",
             "Scope: algebraic identities and finite circuit compilation only.",
             "The imported fast Fourier circuit theorem is not implemented or benchmarked.",
             f"Deterministic seed: {REPORT['seed']}", ""]
    for name, result in REPORT["checks"].items():
        lines.append(f"{name}: {json.dumps(result, sort_keys=True)}")
    (destination / "checks.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()

"""Exhaustive and seeded semantic checks; external contractor is not tested."""
from itertools import combinations, product
import json
import random
import argparse
from pathlib import Path
from cycle_surplus import *


def check_formula(n, formula, threshold, records):
    expected = direct_count(n, formula)
    initial, free_factor, meta = initial_graph(n, formula)
    core, core_factor, reductions = decision_core(initial)
    decision = quotient(core, tree_blocks(core, threshold), True)
    decision, dscalar = remove_scalar_nodes(decision, True)
    decision = bipartize(decision)
    got = bool(free_factor and core_factor and dscalar and exact_contraction(decision))
    assert got == bool(expected), (n, formula, threshold, "decision")
    assert core.beta() <= initial.beta()
    assert len(core.nodes) <= 2 * initial.beta()
    integer = quotient(initial, tree_blocks(initial, threshold))
    integer, iscalar = remove_scalar_nodes(integer)
    integer = bipartize(integer)
    params = digit_parameters(integer)
    coefficients = digit_contraction(integer, params)
    recovered = free_factor * iscalar * decode(coefficients, params["b"])
    assert recovered == expected, (n, formula, threshold, "count")
    weighted_core, wscalar, wreductions = integer_core(initial)
    assert sum(node.height for node in weighted_core.nodes) + len(weighted_core.edges) <= len(initial.edges)
    weighted = quotient(weighted_core, tree_blocks(weighted_core, threshold))
    weighted, wblock_scalar = remove_scalar_nodes(weighted)
    weighted = bipartize(weighted)
    wparams = digit_parameters(weighted)
    wcoefficients = digit_contraction(weighted, wparams)
    recovered_weighted = free_factor * wscalar * wblock_scalar * decode(wcoefficients, wparams["b"])
    assert recovered_weighted == expected, (n, formula, threshold, "weighted_core_count")
    records["integer_core_reductions"] += wreductions
    records["weighted_core_formula_cases"] += 1
    records["formula_cases"] += 1
    records["core_reductions"] += reductions
    records["max_initial_edges"] = max(records["max_initial_edges"], len(initial.edges))
    records["max_decision_edges"] = max(records["max_decision_edges"], len(decision.edges))
    records["max_counting_edges"] = max(records["max_counting_edges"], len(integer.edges))


def check_weighted(records):
    rng = random.Random(20261214)
    for case in range(50):
        edges = [(0, 1), (1, 2), (2, 0)]
        if case % 2:
            edges.append((0, 1))
        nodes = []
        for v in range(3):
            ports = [e for e, endpoints in enumerate(edges) if v in endpoints]
            height = rng.randrange(1, 10)
            values = [rng.randrange((1 << height) + 1) for _ in range(1 << len(ports))]
            nodes.append(Node(ports, values, height))
        graph = Graph(nodes, edges)
        graph.check()
        exact = exact_contraction(graph)
        for vertices in ([0], [0, 1], [0, 1, 2]):
            boundary, _, table = block_table(graph, vertices)
            for mask, expected in enumerate(table):
                assignment = {e: (mask >> j) & 1 for j, e in enumerate(boundary)}
                assert implicit_block_entry(graph, vertices, assignment) == expected
                records["implicit_entry_checks"] += 1
        for b in range(1, 7):
            params = digit_parameters(graph, b)
            coefficients = digit_contraction(graph, params)
            assert decode(coefficients, b) == exact
            records["weighted_lift_cases"] += 1
            if any(c >= 1 << b for c in coefficients):
                records["cases_requiring_carries"] += 1


def check_large_height(records):
    # A K_3,3 network with one edge subdivided sixty times. Every local table
    # is one, so the exact count is 2^69. The weighted core has only nine edges.
    edges = [(u, v) for u in range(3) for v in range(3, 6) if (u, v) != (0, 3)]
    path = [0] + list(range(6, 66)) + [3]
    edges += list(zip(path, path[1:]))
    nodes = []
    for v in range(66):
        ports = [e for e, endpoints in enumerate(edges) if v in endpoints]
        nodes.append(Node(ports, [1] * (1 << len(ports))))
    initial = Graph(nodes, edges)
    initial.check()
    core, scalar, reductions = integer_core(initial)
    params = digit_parameters(core)
    coefficients = digit_contraction(core, params)
    recovered = scalar * decode(coefficients, params["b"])
    assert recovered == 1 << 69
    assert len(core.edges) == 9 and reductions == 60
    assert params["P"] < recovered.bit_length()
    records["large_height_example"] = {
        "initial_edges": 69, "core_edges": 9, "core_reductions": reductions,
        "height_sum": sum(node.height for node in core.nodes),
        "output_bits": recovered.bit_length(), "precision_bits": params["P"],
        "polynomial_length": params["ell"], "base_bits": params["b"],
        "exact_count": str(recovered),
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', default='cycle_surplus_checks.json')
    args = parser.parse_args()
    records = {"status": "passed", "formula_cases": 0, "core_reductions": 0,
               "integer_core_reductions": 0, "weighted_core_formula_cases": 0,
               "max_initial_edges": 0, "max_decision_edges": 0,
               "max_counting_edges": 0, "weighted_lift_cases": 0,
               "cases_requiring_carries": 0, "implicit_entry_checks": 0}
    clauses2 = [(1,), (-1,), (2,), (-2,), (1, 2), (1, -2), (-1, 2), (-1, -2)]
    for mask in range(1 << len(clauses2)):
        formula = [clause for j, clause in enumerate(clauses2) if (mask >> j) & 1]
        for t in (2, 3, 4):
            check_formula(2, formula, t, records)
    clauses3 = [tuple((j + 1) * sign for j, sign in enumerate(signs))
                for signs in product((-1, 1), repeat=3)]
    for m in range(5):
        for formula in combinations(clauses3, m):
            check_formula(3, formula, 3, records)
    special = [([], 4), ([[]], 3), ([[1, -1, 2]], 4),
               ([[1, 1, 2], [1, 2]], 3), ([[1], [-1]], 3)]
    for formula, n in special:
        check_formula(n, formula, 3, records)
    check_weighted(records)
    check_large_height(records)
    records["scope"] = "Compiler identities and finite bounds only; imported subexponential contractor not implemented or rebuilt."
    Path(args.output).write_text(json.dumps(records, indent=2) + "\n")
    print(json.dumps(records, indent=2))


if __name__ == "__main__":
    main()

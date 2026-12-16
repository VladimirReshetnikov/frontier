#!/usr/bin/env python3
"""Exact bounded-degree compiler for Boolean streaming constraints.

This is a compiler and small-instance semantic verifier, not an implementation
of the imported subexponential tensor contraction algorithm.  Each constraint
is a deterministic, ordered, finite-state program.  A final-state weight of
zero rejects; nonnegative integer weights give weighted counting.

All code uses the Python standard library.  Run

    python3 cnf_compiler.py --verify --output compiler_checks.json

The verifier checks exact wire formulas, degrees, bipartiteness, unique
extensions, and weighted counts against direct enumeration.  Exhaustive
network enumeration is deliberately restricted to small fixtures.
"""

from __future__ import annotations

import argparse
from collections import defaultdict
from dataclasses import dataclass, field
import json
from math import comb
from pathlib import Path
import random
from typing import Iterable


def ceil_div(a: int, b: int) -> int:
    return -(-a // b)


@dataclass(frozen=True)
class Constraint:
    """A position-dependent deterministic program on an occurrence word.

    ``transitions[i][state][bit]`` is the next state after occurrence i.
    Variables are zero-based and may repeat.  Every transition is total;
    a rejecting sink is an ordinary state with final weight zero.
    """

    variables: tuple[int, ...]
    transitions: tuple[tuple[tuple[int, int], ...], ...]
    final_weights: tuple[int, ...]
    start_state: int = 0
    name: str = "constraint"

    def __post_init__(self) -> None:
        q = len(self.final_weights)
        if q < 1 or not 0 <= self.start_state < q:
            raise ValueError("invalid state set or initial state")
        if len(self.transitions) != len(self.variables):
            raise ValueError("one transition layer per occurrence is required")
        if any(v < 0 for v in self.variables):
            raise ValueError("variable indices must be nonnegative")
        if any(w < 0 for w in self.final_weights):
            raise ValueError("this compiler requires nonnegative weights")
        for layer in self.transitions:
            if len(layer) != q:
                raise ValueError("every layer must have the same state set")
            if any(len(row) != 2 or any(not 0 <= t < q for t in row)
                   for row in layer):
                raise ValueError("invalid deterministic transition")

    @property
    def q(self) -> int:
        return len(self.final_weights)

    @property
    def state_bits(self) -> int:
        return (self.q - 1).bit_length()

    def prefix_states(self, assignment: int) -> list[int]:
        states = [self.start_state]
        for v, layer in zip(self.variables, self.transitions):
            states.append(layer[states[-1]][(assignment >> v) & 1])
        return states

    def value(self, assignment: int) -> int:
        return self.final_weights[self.prefix_states(assignment)[-1]]


def clause(literals: Iterable[int], name: str = "clause") -> Constraint:
    """Build an OR constraint; signed literals use conventional +/- (v+1)."""
    literals = tuple(literals)
    if any(lit == 0 for lit in literals):
        raise ValueError("literal zero is not allowed")
    layers = []
    for lit in literals:
        layers.append(tuple(tuple(int(bool(s or (bit if lit > 0 else 1-bit)))
                                  for bit in (0, 1)) for s in (0, 1)))
    return Constraint(tuple(abs(lit)-1 for lit in literals), tuple(layers),
                      (0, 1), name=name)


def parity(variables: Iterable[int], target: int = 0) -> Constraint:
    variables = tuple(variables)
    layer = ((0, 1), (1, 0))
    return Constraint(variables, (layer,) * len(variables),
                      tuple(int(s == target) for s in (0, 1)), name="parity")


def exact_cardinality(variables: Iterable[int], target: int) -> Constraint:
    """Count up to target+1; the last state is a rejecting overflow sink."""
    variables = tuple(variables)
    if not 0 <= target <= len(variables):
        raise ValueError("cardinality target out of range")
    q = target + 2
    layer = tuple((s, min(q-1, s+1)) for s in range(q))
    return Constraint(variables, (layer,) * len(variables),
                      tuple(int(s == target) for s in range(q)),
                      name="exact_cardinality")


@dataclass
class Node:
    side: int  # 0 = variable/equality side; 1 = constraint side
    kind: str
    data: dict
    edges: list[int] = field(default_factory=list)


@dataclass
class Network:
    n_variables: int
    constraints: tuple[Constraint, ...]
    degree_cap: int
    nodes: list[Node]
    edges: list[tuple[int, int]]
    active_variables: tuple[int, ...]
    representatives: dict[int, int]
    scalar: int
    expected_wires: int
    literal_occurrences: int

    @property
    def unused_variables(self) -> int:
        return self.n_variables - len(self.active_variables)

    def check_structure(self) -> None:
        if len(self.edges) != self.expected_wires:
            raise AssertionError("exact wire formula failed")
        edge_usage = [0] * len(self.edges)
        for node_id, node in enumerate(self.nodes):
            if len(node.edges) > self.degree_cap:
                raise AssertionError("degree cap exceeded")
            if len(set(node.edges)) != len(node.edges):
                raise AssertionError("duplicate edge port")
            for edge in node.edges:
                if node_id not in self.edges[edge]:
                    raise AssertionError("inconsistent incidence")
                edge_usage[edge] += 1
        if any(count != 2 for count in edge_usage):
            raise AssertionError("each edge must have exactly two ports")
        for left, right in self.edges:
            if (self.nodes[left].side, self.nodes[right].side) != (0, 1):
                raise AssertionError("network is not bipartite")

    def node_value(self, node: Node, edge_assignment: int) -> int:
        bit = lambda e: (edge_assignment >> e) & 1
        if node.kind == "equality":
            values = [bit(e) for e in node.edges]
            return int(not values or all(x == values[0] for x in values))
        data = node.data
        c = self.constraints[data["constraint"]]
        if data["first"]:
            state = c.start_state
        else:
            state = sum(bit(e) << j for j, e in enumerate(data["in"]))
        if state >= c.q:
            return 0
        for pos, edge in data["occurrences"]:
            state = c.transitions[pos][state][bit(edge)]
        if data["last"]:
            return c.final_weights[state]
        output = sum(bit(e) << j for j, e in enumerate(data["out"]))
        return int(output == state)

    def contribution(self, edge_assignment: int) -> int:
        value = self.scalar
        for node in self.nodes:
            value *= self.node_value(node, edge_assignment)
            if not value:
                return 0
        return value

    def lift_assignment(self, assignment: int) -> int:
        """The canonical internal state extension of a variable assignment."""
        prefixes = [c.prefix_states(assignment) for c in self.constraints]
        edge_values: list[int | None] = [None] * len(self.edges)
        for node in self.nodes:
            if node.kind != "equality":
                continue
            d = node.data
            if "variable" in d:
                value = (assignment >> d["variable"]) & 1
            else:
                value = (prefixes[d["constraint"]][d["boundary"]]
                         >> d["state_bit"]) & 1
            for edge in node.edges:
                if edge_values[edge] is not None and edge_values[edge] != value:
                    raise AssertionError("inconsistent canonical extension")
                edge_values[edge] = value
        if any(value is None for value in edge_values):
            raise AssertionError("some edges have no canonical value")
        return sum(int(value) << e for e, value in enumerate(edge_values))

    def exhaustive_count(self, max_edges: int = 20) -> int:
        if len(self.edges) > max_edges:
            raise ValueError("network exceeds the explicit brute-force limit")
        total = sum(self.contribution(x) for x in range(1 << len(self.edges)))
        return total << self.unused_variables

    def working_precision(self) -> int:
        """Bits sufficient for the active-variable nonnegative weighted sum."""
        weight_bits = sum((max(1, max(c.final_weights))-1).bit_length()
                          for c in self.constraints)
        return len(self.active_variables) + weight_bits + 1

    def exhaustive_score_distribution(self, scores: Iterable[int],
                                      max_edges: int = 20) -> list[int]:
        """Verify the zero-extra-wire polynomial weighting construction.

        At one equality tensor per active variable multiply by V^(a_v*x_v).
        Unused variables are restored by multiplying by (1+V^a_v).
        """
        scores = tuple(scores)
        if len(scores) != self.n_variables or any(a < 0 for a in scores):
            raise ValueError("one nonnegative integer score per variable required")
        if len(self.edges) > max_edges:
            raise ValueError("network exceeds the explicit brute-force limit")
        coefficients = [0] * (1 + sum(scores[v] for v in self.active_variables))
        for edge_assignment in range(1 << len(self.edges)):
            value = self.contribution(edge_assignment)
            if value:
                score = sum(scores[v] * ((edge_assignment >> edge) & 1)
                            for v, edge in self.representatives.items())
                coefficients[score] += value
        active = set(self.active_variables)
        for var, score in enumerate(scores):
            if var in active:
                continue
            enlarged = [0] * (len(coefficients) + score)
            for i, value in enumerate(coefficients):
                enlarged[i] += value
                enlarged[i+score] += value
            coefficients = enlarged
        return coefficients


def _path_chunks(d: int, B: int, b: int) -> list[tuple[int, int]]:
    """Split d ports with b state bits at each internal path boundary."""
    k = max(1, ceil_div(d-2*b, B-2*b))
    capacities = [B] if k == 1 else [B-b] + [B-2*b]*(k-2) + [B-b]
    chunks = []
    offset = 0
    for cap in capacities:
        take = min(cap, d-offset)
        if take < 1:
            raise AssertionError("nonminimal path generated an empty block")
        chunks.append((offset, offset+take))
        offset += take
    if offset != d:
        raise AssertionError("path does not accommodate all ports")
    return chunks


def compile_constraints(n_variables: int, constraints: Iterable[Constraint],
                        degree_cap: int) -> Network:
    constraints = tuple(constraints)
    B = degree_cap
    if n_variables < 0 or B < 3:
        raise ValueError("n must be nonnegative and B must be at least three")
    if any(v >= n_variables for c in constraints for v in c.variables):
        raise ValueError("constraint references an undeclared variable")
    if any(B <= 2*c.state_bits for c in constraints if c.variables):
        raise ValueError("B must exceed twice every used register width")

    nodes: list[Node] = []
    edges: list[tuple[int, int]] = []
    occurrences: dict[int, list[tuple[int, int]]] = defaultdict(list)
    scalar = 1
    expected = sum(len(c.variables) for c in constraints)

    def add_node(side: int, kind: str, **data) -> int:
        nodes.append(Node(side, kind, data))
        return len(nodes)-1

    def connect(a: int, b: int) -> int:
        if nodes[a].side == 1:
            a, b = b, a
        if nodes[a].side != 0 or nodes[b].side != 1:
            raise AssertionError("attempted non-bipartite connection")
        eid = len(edges)
        edges.append((a, b))
        nodes[a].edges.append(eid)
        nodes[b].edges.append(eid)
        return eid

    for cid, c in enumerate(constraints):
        d, b = len(c.variables), c.state_bits
        if not d:
            scalar *= c.final_weights[c.start_state]
            continue
        chunks = _path_chunks(d, B, b)
        expected += 2*b*(max(0, d-2*b-1)//(B-2*b))
        blocks = []
        for j, (lo, hi) in enumerate(chunks):
            node_id = add_node(1, "block", constraint=cid, first=(j == 0),
                               last=(j == len(chunks)-1), occurrences=[],
                               **{"in": [], "out": []})
            blocks.append(node_id)
            for pos in range(lo, hi):
                occurrences[c.variables[pos]].append((node_id, pos))
        for j in range(len(blocks)-1):
            for bit_index in range(b):
                mid = add_node(0, "equality", constraint=cid,
                               boundary=chunks[j][1], state_bit=bit_index)
                e1 = connect(mid, blocks[j])
                e2 = connect(mid, blocks[j+1])
                nodes[blocks[j]].data["out"].append(e1)
                nodes[blocks[j+1]].data["in"].append(e2)

    representatives: dict[int, int] = {}
    for var in sorted(occurrences):
        ports = occurrences[var]
        d = len(ports)
        chunks = _path_chunks(d, B, 1)
        expected += 2*(max(0, d-3)//(B-2))
        eq_nodes = []
        for lo, hi in chunks:
            node_id = add_node(0, "equality", variable=var)
            eq_nodes.append(node_id)
            for block, pos in ports[lo:hi]:
                edge = connect(node_id, block)
                nodes[block].data["occurrences"].append((pos, edge))
                representatives.setdefault(var, edge)
        for j in range(len(eq_nodes)-1):
            mid = add_node(1, "equality", variable=var)
            connect(eq_nodes[j], mid)
            connect(eq_nodes[j+1], mid)
    for node in nodes:
        if node.kind == "block":
            node.data["occurrences"].sort()
    net = Network(n_variables, constraints, B, nodes, edges,
                  tuple(sorted(occurrences)), representatives, scalar, expected,
                  sum(len(c.variables) for c in constraints))
    net.check_structure()
    return net


def direct_count(n_variables: int, constraints: Iterable[Constraint]) -> int:
    constraints = tuple(constraints)
    result = 0
    for assignment in range(1 << n_variables):
        value = 1
        for c in constraints:
            value *= c.value(assignment)
        result += value
    return result


def direct_score_distribution(n_variables: int, constraints: Iterable[Constraint],
                              scores: Iterable[int]) -> list[int]:
    constraints, scores = tuple(constraints), tuple(scores)
    if len(scores) != n_variables or any(score < 0 for score in scores):
        raise ValueError("invalid score vector")
    coefficients = [0] * (1 + sum(scores))
    for assignment in range(1 << n_variables):
        value = 1
        for c in constraints:
            value *= c.value(assignment)
        score = sum(a * ((assignment >> v) & 1) for v, a in enumerate(scores))
        coefficients[score] += value
    return coefficients


def count_by_clause_tail(n_variables: int, clauses: Iterable[Iterable[int]],
                         exceptional_count: int, core_oracle=None) -> tuple[int, dict]:
    """Exact inclusion-exclusion wrapper for the longest t clauses.

    The oracle receives (active-variable count, a renamed residual CNF).
    The default oracle is exhaustive enumeration, for small verification only.
    Replacing it by a certified subexponential counter yields the theorem's
    clause-tail running-time bound; this file supplies no such backend.
    """
    clauses = tuple(tuple(c) for c in clauses)
    if not 0 <= exceptional_count <= len(clauses):
        raise ValueError("invalid exceptional clause count")
    if any(lit == 0 or abs(lit) > n_variables for c in clauses for lit in c):
        raise ValueError("invalid literal")
    if core_oracle is None:
        core_oracle = lambda n, cs: direct_count(n, [clause(c) for c in cs])
    order = sorted(range(len(clauses)), key=lambda i: (-len(clauses[i]), i))
    chosen = set(order[:exceptional_count])
    exceptional = tuple(clauses[i] for i in order[:exceptional_count])
    core = tuple(c for i, c in enumerate(clauses) if i not in chosen)
    result, calls, inconsistent, residual_unsat = 0, 0, 0, 0
    for mask in range(1 << exceptional_count):
        pins: dict[int, int] = {}
        contradiction = False
        for i, c in enumerate(exceptional):
            if not ((mask >> i) & 1):
                continue
            for lit in c:
                var, value = abs(lit)-1, int(lit < 0)
                if var in pins and pins[var] != value:
                    contradiction = True
                    break
                pins[var] = value
            if contradiction:
                break
        if contradiction:
            inconsistent += 1
            continue
        residual = []
        for c in core:
            if any(abs(lit)-1 in pins and pins[abs(lit)-1] == int(lit > 0)
                   for lit in c):
                continue
            remaining = tuple(lit for lit in c if abs(lit)-1 not in pins)
            if not remaining:
                contradiction = True
                break
            residual.append(remaining)
        if contradiction:
            residual_unsat += 1
            continue
        active = sorted({abs(lit)-1 for c in residual for lit in c})
        rename = {v: i+1 for i, v in enumerate(active)}
        renamed = tuple(tuple(rename[abs(lit)-1] * (1 if lit > 0 else -1)
                              for lit in c) for c in residual)
        count = core_oracle(len(active), renamed)
        count <<= n_variables - len(pins) - len(active)
        calls += 1
        result += (-1 if mask.bit_count() & 1 else 1) * count
    return result, {"exceptional_clauses": exceptional_count,
                    "core_occurrences": sum(map(len, core)), "oracle_calls": calls,
                    "inconsistent_pinnings": inconsistent,
                    "unsatisfiable_residuals": residual_unsat}


def verify_fixture(name: str, n: int, cs: list[Constraint], B: int,
                   expected_count: int | None = None) -> dict:
    net = compile_constraints(n, cs, B)
    direct = direct_count(n, cs)
    if expected_count is not None and direct != expected_count:
        raise AssertionError("fixture's independently specified count failed")
    if direct >= 1 << (net.working_precision() + net.unused_variables):
        raise AssertionError("working precision does not bound the count")
    for assignment in range(1 << n):
        value = 1
        for c in cs:
            value *= c.value(assignment)
        if net.contribution(net.lift_assignment(assignment)) != value:
            raise AssertionError("canonical extension has the wrong weight")
    exhaustive = len(net.edges) <= 18
    scanned = 0
    if exhaustive:
        if net.exhaustive_count(max_edges=18) != direct:
            raise AssertionError("network and direct counts differ")
        seen: dict[int, int] = defaultdict(int)
        for edge_assignment in range(1 << len(net.edges)):
            scanned += 1
            if not net.contribution(edge_assignment):
                continue
            assignment = sum(((edge_assignment >> edge) & 1) << var
                             for var, edge in net.representatives.items())
            if edge_assignment != net.lift_assignment(assignment):
                raise AssertionError("a noncanonical nonzero extension exists")
            seen[assignment] += 1
            if seen[assignment] > 1:
                raise AssertionError("nonzero extension is not unique")
    return {"name": name, "variables": n, "occurrences": net.literal_occurrences,
            "cap": B, "wires": len(net.edges), "expected_wires": net.expected_wires,
            "maximum_degree": max((len(v.edges) for v in net.nodes), default=0),
            "count": direct, "exhaustive_edge_assignments": scanned,
            "working_precision": net.working_precision(),
            "all_variable_lifts_checked": 1 << n}


def run_verification() -> dict:
    fixtures = [
        ("no_constraints", 3, [], 3, 8),
        ("empty_clause", 2, [clause(())], 3, 0),
        ("negative_unit_and_unused", 2, [clause((-1,))], 3, 2),
        ("long_or", 6, [clause(range(1, 7))], 3, 63),
        ("split_high_occurrence_variable", 3,
         [clause(x) for x in ((1, 2), (1, -2), (1, 3), (1, -3))], 3, 4),
        ("both_sides_split", 2, [clause((1, 1, 1, 1, 2))], 3, 3),
        ("long_parity", 7, [parity(range(7), 1)], 3, 64),
        ("long_exact_cardinality", 6, [exact_cardinality(range(6), 2)], 5, comb(6, 2)),
        ("mixed_clause_and_parity", 3, [clause((1, -2, 3)), parity(range(3))], 3, None),
        ("large_structure_small_assignment_space", 1, [clause([1]*12)], 3, 1),
    ]
    base = clause((1, 2, 3, 4))
    weighted = Constraint(base.variables, base.transitions, (2, 5), name="weighted_or")
    fixtures.append(("weighted_final_states", 4, [weighted], 3, 77))
    rng = random.Random(20261214)
    for i in range(32):
        n, d, q = rng.randrange(1, 5), rng.randrange(1, 8), rng.randrange(1, 5)
        variables = tuple(rng.randrange(n) for _ in range(d))
        transitions = tuple(tuple((rng.randrange(q), rng.randrange(q)) for _ in range(q))
                            for _ in range(d))
        weights = tuple(rng.randrange(4) for _ in range(q))
        c = Constraint(variables, transitions, weights, rng.randrange(q), "random")
        B = max(3, 2*c.state_bits+1)
        fixtures.append((f"deterministic_random_{i:02d}", n, [c], B, None))
    rows = [verify_fixture(*fixture) for fixture in fixtures]
    score_fixtures = [
        ("weighted_hamming", 4, [weighted], 3, (1, 1, 1, 1), [2, 20, 30, 20, 5]),
        ("unused_hamming", 2, [clause((-1,))], 3, (1, 1), [1, 1, 0]),
        ("nonuniform_scores", 3, [clause((1, -2, 3))], 3, (1, 2, 4), None),
    ]
    score_rows = []
    for name, n, cs, B, scores, expected in score_fixtures:
        net = compile_constraints(n, cs, B)
        direct = direct_score_distribution(n, cs, scores)
        actual = net.exhaustive_score_distribution(scores)
        if actual != direct or (expected is not None and direct != expected):
            raise AssertionError("polynomial score enumeration failed")
        score_rows.append({"name": name, "scores": list(scores),
                           "coefficients": actual, "extra_wires": 0})
    tail_rows = []
    for i in range(12):
        n = rng.randrange(1, 6)
        cs = [tuple(rng.choice((-1, 1)) * (rng.randrange(n)+1)
                    for _ in range(rng.randrange(0, 7))) for _ in range(6)]
        expected = direct_count(n, [clause(c) for c in cs])
        for t in range(len(cs)+1):
            actual, stats = count_by_clause_tail(n, cs, t)
            if actual != expected:
                raise AssertionError("clause-tail inclusion-exclusion failed")
            tail_rows.append({"fixture": i, "count": actual, **stats})
    # Exhaustive arithmetic check of the exact path-size identity, independent
    # of semantic fixtures and including zero-width state registers.
    path_cases = 0
    for B in range(3, 20):
        for b in range((B-1)//2+1):
            if 2*b >= B:
                continue
            for d in range(1, 201):
                k = max(1, ceil_div(d-2*b, B-2*b))
                if k-1 != max(0, d-2*b-1)//(B-2*b):
                    raise AssertionError("closed-form path count failed")
                chunks = _path_chunks(d, B, b)
                if len(chunks) != k:
                    raise AssertionError("path construction length failed")
                path_cases += 1
    return {"status": "PASS", "scope": "compiler and finite exact semantics only",
            "not_implemented": "subexponential contraction backend",
            "fixture_count": len(rows), "path_formula_cases": path_cases,
            "exhaustive_edge_assignments": sum(r["exhaustive_edge_assignments"] for r in rows),
            "variable_lifts": sum(r["all_variable_lifts_checked"] for r in rows),
            "polynomial_score_fixtures": score_rows,
            "clause_tail_cases": len(tail_rows),
            "clause_tail_oracle_calls": sum(r["oracle_calls"] for r in tail_rows),
            "clause_tail_results": tail_rows,
            "fixtures": rows}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true", help="run exact finite verification")
    parser.add_argument("--output", type=Path, help="write JSON verification results")
    args = parser.parse_args()
    if not args.verify:
        parser.error("use --verify, or import the compiler as a Python module")
    result = run_verification()
    rendered = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(rendered)
    print(json.dumps({k: v for k, v in result.items()
                      if k not in ("fixtures", "clause_tail_results")}, sort_keys=True))


if __name__ == "__main__":
    main()

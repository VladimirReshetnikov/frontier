#!/usr/bin/env python3
"""Exact degree-capped SU(2) formula compiler for classical knot diagrams.

This module contains no general real-feasibility solver.  A compiled formula
is equivalent to KNOTTEDNESS: exact SAT means KNOTTED, exact UNSAT means UNKNOT.
The separate two-seed command is a source-pinned restricted-class recognizer.
All arithmetic in the new compiler is standard-library integer arithmetic.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
from typing import NamedTuple

from vendor_fastunknot.diagram import Diagram, DiagramError, DisjointSet
from vendor_fastunknot.two_meridian import two_meridian_decide


SCHEMA = "unknot-checkpoint-plan-v1"
COMMIT = "731087dd2fbe8113255902f55d74edf727347043"


class PlanError(ValueError):
    pass


class CompilerLimit(RuntimeError):
    """Incomplete compilation; never a knot verdict."""


class Model(NamedTuple):
    diagram: Diagram
    digest: str
    arcs: int
    crossings: tuple[tuple[int, int, int, int], ...]


def model_from_diagram(diagram: Diagram) -> Model:
    """Revalidate PD and construct its actual signed Wirtinger meridians."""
    diagram = Diagram.from_pd(diagram.pd)
    digest = hashlib.sha256(json.dumps(diagram.pd, separators=(",", ":")).encode("ascii")).hexdigest()
    c = diagram.crossings
    if not c:
        return Model(diagram, digest, 0, ())
    dsu = DisjointSet(2*c)
    for _, b, _, d in diagram.pd:
        dsu.union(b, d)
    names, owners = {}, []
    for edge in range(2*c):
        owners.append(names.setdefault(dsu.find(edge), len(names)))
    crossings = []
    for row, (incoming, _), sign in zip(diagram.pd, diagram.incoming_slots(), diagram.signs()):
        crossings.append((owners[row[1]], owners[row[incoming]],
                          owners[row[(incoming+2) % 4]], sign))
    if len(names) != c:
        raise DiagramError("unexpected Wirtinger arc count for a one-component diagram")
    return Model(diagram, digest, len(names), tuple(crossings))


def model_from_json(data) -> Model:
    """Validate grid integer types before the unchanged upstream parser.

    Python treats bool as an int in indexing and comparisons.  JSON grid
    coordinates must instead be actual integers; neither bool nor float
    coordinates are accepted, even when their numeric values are integral.
    """
    if type(data) is dict:
        if "rows" in data:
            rows = data["rows"]
            if (type(rows) is not list or any(type(row) is not list for row in rows)
                    or any(type(value) is not int for row in rows for value in row)):
                raise DiagramError("grid rows must contain integer column labels, excluding booleans")
        if "x" in data:
            x, o = data["x"], data.get("o")
            if (type(x) is not list or type(o) is not list
                    or any(type(value) is not int for value in x)
                    or any(type(value) is not int for value in o)):
                raise DiagramError("grid x/o arrays must contain integer column labels, excluding booleans")
    return model_from_diagram(Diagram.from_json(data))


def load_model(path) -> Model:
    data = json.loads(Path(path).read_text(encoding="utf-8"))
    return model_from_json(data)


def _rules(model):
    for index, (over, incoming, outgoing, _) in enumerate(model.crossings):
        yield over, incoming, outgoing, index, 1
        yield over, outgoing, incoming, index, -1


def _plan(model, policy, cap, seeds, derivations, degrees):
    degree = max(degrees, default=1)
    k = len(seeds)
    return dict(schema=SCHEMA, input_sha256=model.digest, arc_count=model.arcs,
                policy=policy, cap_hex=None if cap is None else hex(cap),
                seeds=seeds, derivations=derivations,
                formal_degrees_hex=[hex(d) for d in degrees],
                max_degree_hex=hex(degree), variable_count=3*max(0, k-1),
                score_hex=hex((degree+1)**max(0, k-1)))


def all_seed_plan(model):
    return _plan(model, "all-seed", None, list(range(model.arcs)), [], [1]*model.arcs)


def overarc_plan(model):
    """Seed every distinct overarc, then propagate around the underpassing cycle."""
    seeds = sorted({row[0] for row in model.crossings})
    degrees = [1 if i in seeds else 0 for i in range(model.arcs)]
    trace = []
    rules = list(_rules(model))
    while len(trace)+len(seeds) < model.arcs:
        for over, source, target, crossing, direction in rules:
            if degrees[over] and degrees[source] and not degrees[target]:
                degrees[target] = 2*degrees[over]+degrees[source]
                trace.append([target, crossing, direction])
                break
        else:
            raise ArithmeticError("overarc closure failed on the connected underpassing cycle")
    plan = _plan(model, "overarcs", None, seeds, trace, degrees)
    verify_plan(model, plan)
    return plan


def cap_plan(model, cap):
    """Fire the first eligible original rule; otherwise checkpoint first unknown.

    The rule order is crossing order, forward then reverse.  An assigned arc
    is never redefined.  The output is a checked trace, not an optimal trace.
    """
    if type(cap) is not int or cap < 1:
        raise PlanError("degree cap must be a positive integer")
    degrees = [0]*model.arcs
    rules = list(_rules(model))
    seeds, trace = [], []
    remaining = model.arcs
    while remaining:
        for over, source, target, crossing, direction in rules:
            if degrees[target] or not degrees[over] or not degrees[source]:
                continue
            degree = 2*degrees[over] + degrees[source]
            if degree <= cap:
                degrees[target] = degree
                trace.append([target, crossing, direction])
                break
        else:
            target = degrees.index(0)
            seeds.append(target)
            degrees[target] = 1
        remaining -= 1
    result = _plan(model, "degree-cap", cap, seeds, trace, degrees)
    verify_plan(model, result)
    return result


def candidate_caps(m):
    """Powers of two from one through the first value at least 3**m."""
    last = 3**m
    cap = 1
    while True:
        yield cap
        if cap >= last:
            break
        cap *= 2


def profile(model):
    plans = [all_seed_plan(model), overarc_plan(model)]
    plans.extend(cap_plan(model, cap) for cap in candidate_caps(model.arcs))
    def score(plan):
        return (int(plan["score_hex"], 16), plan["variable_count"],
                int(plan["max_degree_hex"], 16), 0 if plan["policy"] == "all-seed" else 1)
    best = min(plans, key=score)
    return dict(schema="unknot-checkpoint-profile-v1", input_sha256=model.digest,
                crossings=model.diagram.crossings, arc_count=model.arcs,
                selection="minimum exact H=(D+1)^(k-1) over this deterministic candidate family",
                optimal_over_all_traces=False, selected_plan=best,
                candidates=[dict(policy=p["policy"], cap_hex=p["cap_hex"],
                                 seed_count=len(p["seeds"]), max_degree_hex=p["max_degree_hex"],
                                 variable_count=p["variable_count"], score_hex=p["score_hex"])
                            for p in plans])


def _hex_integer(value, name, *, positive=False):
    if type(value) is not str:
        raise PlanError(name+" must be a canonical hexadecimal integer string")
    try:
        number = int(value, 16)
    except ValueError as exc:
        raise PlanError(name+" is not hexadecimal") from exc
    if hex(number) != value or number < int(positive):
        raise PlanError(name+" is not a canonical allowed integer")
    return number


def verify_plan(model, plan):
    """Strict source-bound replay; does not rerun greedy discovery."""
    keys = {"schema", "input_sha256", "arc_count", "policy", "cap_hex", "seeds",
            "derivations", "formal_degrees_hex", "max_degree_hex", "variable_count", "score_hex"}
    if type(plan) is not dict or set(plan) != keys or plan["schema"] != SCHEMA:
        raise PlanError("unsupported or noncanonical plan schema")
    if (plan["input_sha256"] != model.digest or type(plan["arc_count"]) is not int
            or plan["arc_count"] != model.arcs):
        raise PlanError("plan is not bound to this input")
    seeds, trace = plan["seeds"], plan["derivations"]
    if (type(seeds) is not list or type(trace) is not list
            or any(type(s) is not int or not 0 <= s < model.arcs for s in seeds)
            or seeds != sorted(set(seeds)) or (model.arcs and not seeds)
            or len(trace) != model.arcs-len(seeds)):
        raise PlanError("invalid seed set or derivation count")
    degrees = [0]*model.arcs
    for seed in seeds:
        degrees[seed] = 1
    for step in trace:
        if (type(step) is not list or len(step) != 3
                or any(type(x) is not int for x in step)):
            raise PlanError("invalid derivation record")
        target, index, direction = step
        if (not 0 <= target < model.arcs or degrees[target] or
                not 0 <= index < len(model.crossings) or direction not in (-1, 1)):
            raise PlanError("derivation redefines an arc or names an invalid crossing")
        over, incoming, outgoing, _ = model.crossings[index]
        source, dest = (incoming, outgoing) if direction == 1 else (outgoing, incoming)
        if dest != target or not degrees[over] or not degrees[source]:
            raise PlanError("derivation is not an acyclic original crossing rule")
        degrees[target] = 2*degrees[over] + degrees[source]
    if any(not d for d in degrees):
        raise PlanError("derivation does not cover all arcs")
    if type(plan["formal_degrees_hex"]) is not list:
        raise PlanError("degree vector must be a list")
    actual = [_hex_integer(x, "formal degree", positive=True) for x in plan["formal_degrees_hex"]]
    if actual != degrees:
        raise PlanError("incorrect formal degrees")
    degree = max(degrees, default=1)
    if _hex_integer(plan["max_degree_hex"], "degree bound", positive=True) != degree:
        raise PlanError("incorrect maximum formal degree")
    if (type(plan["variable_count"]) is not int or
            plan["variable_count"] != 3*max(0, len(seeds)-1)):
        raise PlanError("incorrect variable count")
    if _hex_integer(plan["score_hex"], "score", positive=True) != (degree+1)**max(0, len(seeds)-1):
        raise PlanError("incorrect exact selection score")
    if plan["policy"] == "degree-cap":
        if _hex_integer(plan["cap_hex"], "degree cap", positive=True) < degree:
            raise PlanError("degree cap exceeded")
    elif plan["policy"] == "all-seed":
        if plan["cap_hex"] is not None or seeds != list(range(model.arcs)) or trace:
            raise PlanError("invalid all-seed plan")
    elif plan["policy"] == "overarcs":
        if (plan["cap_hex"] is not None or seeds != sorted({row[0] for row in model.crossings})
                or degree > 2*(model.arcs-len(seeds))+1):
            raise PlanError("invalid overarc seed set or degree bound")
    else:
        raise PlanError("unknown plan policy")
    return True


class SparseRing:
    """Normalized integer sparse polynomials, exponent tuples in variable order."""
    def __init__(self, variables, *, max_terms=100_000, max_products=5_000_000,
                 max_coefficient_bits=262_144, max_degree=256):
        self.variables = list(variables)
        self.zero_exp = (0,)*len(variables)
        self.max_terms, self.max_products = max_terms, max_products
        self.max_coefficient_bits, self.max_degree = max_coefficient_bits, max_degree
        for value in (max_terms, max_products, max_coefficient_bits, max_degree):
            if value is not None and (type(value) is not int or value < 0):
                raise ValueError("compiler limits must be nonnegative integers or None")
        self.products = self.peak_terms = self.peak_coefficient_bits = 0

    def constant(self, value):
        return {} if not value else {self.zero_exp: value}

    def variable(self, index):
        exp = [0]*len(self.variables)
        exp[index] = 1
        return {tuple(exp): 1}

    @staticmethod
    def degree(poly):
        return max((sum(e) for e in poly), default=0)

    def _coefficient(self, value):
        bits = abs(value).bit_length()
        self.peak_coefficient_bits = max(self.peak_coefficient_bits, bits)
        if self.max_coefficient_bits is not None and bits > self.max_coefficient_bits:
            raise CompilerLimit("coefficient-bit allowance exceeded")

    def _check(self, poly):
        self.peak_terms = max(self.peak_terms, len(poly))
        if self.max_terms is not None and len(poly) > self.max_terms:
            raise CompilerLimit("per-polynomial monomial allowance exceeded")
        return poly

    def add(self, left, right, scale=1):
        result = dict(left)
        for exp, coefficient in right.items():
            value = result.get(exp, 0)+scale*coefficient
            self._coefficient(value)
            if value:
                result[exp] = value
            else:
                result.pop(exp, None)
            self._check(result)
        return result

    def scale(self, poly, value):
        result = {e: value*c for e, c in poly.items() if value*c}
        for c in result.values():
            self._coefficient(c)
        return self._check(result)

    def multiply(self, left, right):
        if (self.max_degree is not None and left and right
                and self.degree(left)+self.degree(right) > self.max_degree):
            raise CompilerLimit("intermediate polynomial degree allowance exceeded")
        result = {}
        for e, a in left.items():
            for f, b in right.items():
                self.products += 1
                if self.max_products is not None and self.products > self.max_products:
                    raise CompilerLimit("monomial-product allowance exceeded")
                exp = tuple(x+y for x, y in zip(e, f))
                value = result.get(exp, 0)+a*b
                self._coefficient(value)
                if value:
                    result[exp] = value
                else:
                    result.pop(exp, None)
                self._check(result)
        return result

    def square(self, poly):
        return self.multiply(poly, poly)

    def dot(self, left, right):
        result = {}
        for x, y in zip(left, right):
            result = self.add(result, self.multiply(x, y))
        return result

    def cross(self, left, right):
        return [self.add(self.multiply(left[(j+1) % 3], right[(j+2) % 3]),
                         self.multiply(left[(j+2) % 3], right[(j+1) % 3]), -1)
                for j in range(3)]

    def reflect(self, over, source):
        twice_dot = self.scale(self.dot(over, source), 2)
        return [self.add(self.multiply(twice_dot, over[j]), source[j], -1) for j in range(3)]


def encode_poly(poly):
    """Hex coefficient strings avoid interpreter-specific decimal size ceilings."""
    return [[hex(coefficient), list(exp)] for exp, coefficient in sorted(poly.items())]


def decode_poly(records, variables):
    result = {}
    if type(records) is not list:
        raise ValueError("polynomial must be a list")
    previous = None
    for term in records:
        if type(term) is not list or len(term) != 2:
            raise ValueError("invalid term")
        coefficient, exp = term
        if type(coefficient) is not str:
            raise ValueError("coefficient must be hexadecimal")
        number = int(coefficient, 16)
        if not number or hex(number) != coefficient:
            raise ValueError("noncanonical coefficient")
        if (type(exp) is not list or len(exp) != variables
                or any(type(x) is not int or x < 0 for x in exp)):
            raise ValueError("invalid exponent vector")
        key = tuple(exp)
        if previous is not None and key <= previous:
            raise ValueError("terms must be unique and lexicographically sorted")
        previous = key
        result[key] = number
    return result


def evaluate(poly, point):
    """Exact evaluation also works over Fraction or a caller's algebraic field."""
    answer = 0
    for exp, coefficient in poly.items():
        term = coefficient
        for value, power in zip(point, exp):
            term *= value**power
        answer += term
    return answer


def compile_formula(model, plan, **limits):
    verify_plan(model, plan)
    seeds = plan["seeds"]
    variables = [f"a{seed}_{axis}" for seed in seeds[1:] for axis in "xyz"]
    ring = SparseRing(variables, **limits)
    values = {}
    if seeds:
        values[seeds[0]] = [ring.constant(0), ring.constant(0), ring.constant(1)]
    for index, seed in enumerate(seeds[1:]):
        values[seed] = [ring.variable(3*index+j) for j in range(3)]
    for target, crossing, direction in plan["derivations"]:
        over, incoming, outgoing, _ = model.crossings[crossing]
        source = incoming if direction == 1 else outgoing
        values[target] = ring.reflect(values[over], values[source])
    residuals = []
    F = {}
    for seed in seeds:
        residual = ring.add(ring.dot(values[seed], values[seed]), ring.constant(1), -1)
        residuals.append(dict(kind="seed-norm", arc=seed, polynomial=encode_poly(residual)))
        F = ring.add(F, ring.square(residual))
    for index, (over, incoming, outgoing, sign) in enumerate(model.crossings):
        delta = [ring.add(values[incoming][j], values[outgoing][j], -1) for j in range(3)]
        total = [ring.add(values[incoming][j], values[outgoing][j]) for j in range(3)]
        # Traceless conjugation has the same formula for either crossing sign.
        equations = [ring.dot(values[over], delta)] + ring.cross(values[over], total)
        for coordinate, residual in enumerate(equations):
            residuals.append(dict(kind="crossing", crossing=index, coordinate=coordinate,
                                  polynomial=encode_poly(residual)))
            F = ring.add(F, ring.square(residual))
    G = {}
    for seed in seeds[1:]:
        G = ring.add(G, ring.square(values[seed][0]))
        G = ring.add(G, ring.square(values[seed][1]))
    D = int(plan["max_degree_hex"], 16)
    if ring.degree(F) > 4*D or ring.degree(G) > 2:
        raise ArithmeticError("degree theorem violated by compiler")
    result = dict(schema="unknot-checkpoint-formula-v1", status="COMPILED", solver_included=False,
                  input_pd=[list(row) for row in model.diagram.pd], input_sha256=model.digest,
                  source_commit=COMMIT, plan=plan, variables=variables,
                  crossing_relations=[list(row) for row in model.crossings],
                  arc_polynomials=[[encode_poly(p) for p in values[i]] for i in range(model.arcs)],
                  residuals=residuals, F=encode_poly(F), G=encode_poly(G),
                  assertion="F = 0 and G > 0",
                  exact_solver_semantics={"SAT": "KNOTTED", "UNSAT": "UNKNOT", "UNKNOWN": "INCONCLUSIVE"},
                  direct_verdict="UNKNOT" if len(seeds) <= 1 else None,
                  direct_reason="crossing-free or checked single-meridian derivation" if len(seeds) <= 1 else None,
                  statistics=dict(seed_count=len(seeds), variables=len(variables),
                                  formal_degree_hex=hex(D), actual_F_degree=ring.degree(F),
                                  actual_G_degree=ring.degree(G), F_terms=len(F), G_terms=len(G),
                                  monomial_products=ring.products, peak_terms=ring.peak_terms,
                                  peak_coefficient_bits=ring.peak_coefficient_bits))
    return result


def smt2(formula):
    variables = formula["variables"]
    F, G = decode_poly(formula["F"], len(variables)), decode_poly(formula["G"], len(variables))
    lines = ["; Generated exact integer-polynomial encoding; no solver is bundled.",
             "; On this validated classical knot input: exact SAT=KNOTTED; exact UNSAT=UNKNOT.",
             "; UNKNOWN, timeout, incomplete search, and approximate feasibility are INCONCLUSIVE.",
             "; Input SHA256: "+formula["input_sha256"], "(set-logic QF_NRA)"]
    for name in variables:
        lines.append(f"(declare-fun {name} () Real)")
    maxima = [0]*len(variables)
    for poly in (F, G):
        for exp in poly:
            maxima = [max(a, b) for a, b in zip(maxima, exp)]
    powers = {}
    for i, (name, maximum) in enumerate(zip(variables, maxima)):
        powers[i, 0] = name
        for bit in range(1, maximum.bit_length()):
            symbol = f"pow_{i}_{bit}"
            previous = powers[i, bit-1]
            lines.append(f"(define-fun {symbol} () Real (* {previous} {previous}))")
            powers[i, bit] = symbol
    def decimal(n):
        # Avoid changing Python's process-global decimal digit ceiling.
        if n < 10**9:
            return str(n)
        chunks = []
        while n:
            n, digit = divmod(n, 10**9)
            chunks.append(digit)
        return str(chunks[-1])+"".join(f"{x:09d}" for x in reversed(chunks[:-1]))
    def integer(n):
        return decimal(n) if n >= 0 else "(- "+decimal(-n)+")"
    def expression(poly):
        terms = []
        for exp, coefficient in sorted(poly.items()):
            factors = []
            if coefficient != 1 or not any(exp):
                factors.append(integer(coefficient))
            for i, exponent in enumerate(exp):
                factors.extend(powers[i, bit] for bit in range(exponent.bit_length()) if (exponent >> bit) & 1)
            terms.append(factors[0] if len(factors) == 1 else "(* "+" ".join(factors)+")")
        return "0" if not terms else terms[0] if len(terms) == 1 else "(+ "+" ".join(terms)+")"
    lines += ["(define-fun F () Real "+expression(F)+")",
              "(define-fun G () Real "+expression(G)+")",
              "(assert (= F 0))", "(assert (> G 0))", "(check-sat)"]
    return "\n".join(lines)+"\n"


def choose_plan(model, choice):
    if choice == "best":
        return profile(model)["selected_plan"]
    if choice == "all-seed":
        return all_seed_plan(model)
    if choice == "overarcs":
        return overarc_plan(model)
    return cap_plan(model, int(choice, 0))


def _write_json(path, data):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(json.dumps(data, indent=2, sort_keys=True)+"\n", encoding="utf-8")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    for command in ("profile", "compile", "two-seed"):
        p = sub.add_parser(command)
        p.add_argument("input", help="JSON PD, braid closure, or grid")
        p.add_argument("--output", help="JSON path, or prefix for compile's .json/.smt2 pair")
        if command == "compile":
            p.add_argument("--plan", default="best", help="best, all-seed, overarcs, or positive integer degree cap")
            p.add_argument("--max-terms", type=int, default=100_000)
            p.add_argument("--max-products", type=int, default=5_000_000)
            p.add_argument("--max-coefficient-bits", type=int, default=262_144)
            p.add_argument("--max-degree", type=int, default=256)
            p.add_argument("--uncapped", action="store_true", help="disable compiler resource allowances")
        elif command == "two-seed":
            p.add_argument("--seconds", type=float, default=5.0)
            p.add_argument("--max-work", type=int, default=2_000_000)
            p.add_argument("--max-attempts", type=int, default=10_000)
            p.add_argument("--uncapped", action="store_true", help="exhaust the one/two-seed class")
    args = parser.parse_args(argv)
    try:
        model = load_model(args.input)
        if args.command == "profile":
            result = profile(model)
        elif args.command == "two-seed":
            result = two_meridian_decide(model.diagram,
                        seconds=None if args.uncapped else args.seconds,
                        max_work=None if args.uncapped else args.max_work,
                        max_attempts=None if args.uncapped else args.max_attempts)
        else:
            limits = {name: None if args.uncapped else getattr(args, name)
                      for name in ("max_terms", "max_products", "max_coefficient_bits", "max_degree")}
            formula = compile_formula(model, choose_plan(model, args.plan), **limits)
            exported = smt2(formula)
            if args.output:
                prefix = Path(args.output)
                json_path, smt_path = str(prefix)+".json", str(prefix)+".smt2"
                _write_json(json_path, formula)
                Path(smt_path).write_text(exported, encoding="utf-8")
                result = dict(status="COMPILED", solver_included=False, json=json_path, smt2=smt_path,
                              direct_verdict=formula["direct_verdict"], statistics=formula["statistics"])
            else:
                result = formula
        if args.output and args.command != "compile":
            _write_json(args.output, result)
        print(json.dumps(result, indent=2, sort_keys=True))
        return 0
    except CompilerLimit as exc:
        print(json.dumps(dict(status="INCONCLUSIVE", phase="compilation", reason=str(exc))))
        return 2
    except (ValueError, TypeError, KeyError, OSError) as exc:
        print(json.dumps(dict(status="ERROR", reason=str(exc))))
        return 1


if __name__ == "__main__":
    raise SystemExit(main())

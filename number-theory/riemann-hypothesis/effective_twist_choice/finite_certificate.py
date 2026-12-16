#!/usr/bin/env python3
"""Exact, finite checks on stored Gaussian-rational polynomials.

This program is an executable demonstration of a certificate interface.
It does not generate Dirichlet L-function tables, prove an analytic
approximation bound, establish a zero-density estimate, or prove that
the research bound contains a successful prime.

Every admissible prime up to the supplied finite D must have a table
record. Every explicitly required slot and node must be present exactly
once. Selection inspects primes in increasing numerical order and stops
at the first whose exact values and derivatives pass every required row.

Only the Python standard library is needed.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path
from typing import Any


class CertificateFormatError(ValueError):
    """The input is incomplete, ambiguous, or outside the exact schema."""


@dataclass(frozen=True)
class GaussianRational:
    re: Fraction
    im: Fraction

    def __add__(self, other: "GaussianRational") -> "GaussianRational":
        return GaussianRational(self.re + other.re, self.im + other.im)

    def __mul__(self, other: "GaussianRational") -> "GaussianRational":
        return GaussianRational(
            self.re * other.re - self.im * other.im,
            self.re * other.im + self.im * other.re,
        )

    def raw_common_denominator(self) -> tuple[int, int, int]:
        """Return integers (u,v,E), E>0, representing (u+iv)/E."""
        denominator = math.lcm(self.re.denominator, self.im.denominator)
        return (
            self.re.numerator * (denominator // self.re.denominator),
            self.im.numerator * (denominator // self.im.denominator),
            denominator,
        )

    def json_value(self) -> dict[str, list[int]]:
        return {
            "re": [self.re.numerator, self.re.denominator],
            "im": [self.im.numerator, self.im.denominator],
        }


ZERO = GaussianRational(Fraction(0), Fraction(0))


def _integer(value: Any, location: str, minimum: int | None = None) -> int:
    # bool is an int subclass; accepting true as a denominator is undesirable.
    if type(value) is not int:
        raise CertificateFormatError(f"{location} must be an integer")
    if minimum is not None and value < minimum:
        raise CertificateFormatError(f"{location} must be at least {minimum}")
    return value


def _object(value: Any, location: str) -> dict[str, Any]:
    if not isinstance(value, dict):
        raise CertificateFormatError(f"{location} must be an object")
    return value


def _array(value: Any, location: str) -> list[Any]:
    if not isinstance(value, list):
        raise CertificateFormatError(f"{location} must be an array")
    return value


def _required(obj: dict[str, Any], key: str, location: str) -> Any:
    if key not in obj:
        raise CertificateFormatError(f"missing {location}.{key}")
    return obj[key]


def _nonempty_name(value: Any, location: str) -> str:
    if not isinstance(value, str) or not value:
        raise CertificateFormatError(f"{location} must be a nonempty string")
    return value


def _name_list(value: Any, location: str) -> tuple[str, ...]:
    names = tuple(
        _nonempty_name(item, f"{location}[{i}]")
        for i, item in enumerate(_array(value, location))
    )
    if not names:
        raise CertificateFormatError(f"{location} must not be empty")
    if len(set(names)) != len(names):
        raise CertificateFormatError(f"{location} contains duplicate names")
    return names


def parse_fraction(value: Any, location: str) -> Fraction:
    parts = _array(value, location)
    if len(parts) != 2:
        raise CertificateFormatError(
            f"{location} must be [integer numerator, positive integer denominator]"
        )
    numerator = _integer(parts[0], f"{location}[0]")
    denominator = _integer(parts[1], f"{location}[1]", 1)
    return Fraction(numerator, denominator)


def parse_gaussian(value: Any, location: str) -> GaussianRational:
    obj = _object(value, location)
    return GaussianRational(
        parse_fraction(_required(obj, "re", location), f"{location}.re"),
        parse_fraction(_required(obj, "im", location), f"{location}.im"),
    )


def horner_value_and_derivative(
    coefficients: tuple[GaussianRational, ...] | list[GaussianRational],
    point: GaussianRational,
) -> tuple[GaussianRational, GaussianRational]:
    """Exact simultaneous Horner evaluation; coefficients are ascending."""
    if not coefficients:
        raise CertificateFormatError("a polynomial must have at least one coefficient")
    value, derivative = ZERO, ZERO
    for coefficient in reversed(coefficients):
        derivative = derivative * point + value
        value = value * point + coefficient
    return value, derivative


def lower_comparison(
    value: GaussianRational, numerator: int, denominator: int
) -> dict[str, Any]:
    """Compare |value| >= numerator/denominator by clearing squared denominators."""
    numerator = _integer(numerator, "lower numerator", 0)
    denominator = _integer(denominator, "lower denominator", 1)
    re, im, raw_denominator = value.raw_common_denominator()
    left = numerator * numerator * raw_denominator * raw_denominator
    right = denominator * denominator * (re * re + im * im)
    return {"left": left, "relation": "<=", "right": right, "passed": left <= right}


def derivative_comparison(
    derivative: GaussianRational, cap: int
) -> dict[str, Any]:
    """Compare |derivative| <= cap by clearing squared denominators."""
    cap = _integer(cap, "derivative cap", 0)
    re, im, raw_denominator = derivative.raw_common_denominator()
    left = re * re + im * im
    right = cap * cap * raw_denominator * raw_denominator
    return {"left": left, "relation": "<=", "right": right, "passed": left <= right}


def is_prime(number: int) -> bool:
    if number < 2:
        return False
    if number % 2 == 0:
        return number == 2
    return all(number % divisor for divisor in range(3, math.isqrt(number) + 1, 2))


def candidate_primes(modulus: int, residue: int, bound: int) -> tuple[int, ...]:
    """All primes p<=bound with p=residue mod modulus."""
    return tuple(
        number
        for number in range(2, bound + 1)
        if number % modulus == residue and is_prime(number)
    )


@dataclass(frozen=True)
class ParsedCertificate:
    modulus: int
    residue: int
    bound: int
    margin_denominator: int
    derivative_cap: int
    slots: tuple[str, ...]
    node_ids: tuple[str, ...]
    nodes: dict[str, GaussianRational]
    primes: tuple[int, ...]
    tables: dict[int, dict[str, tuple[GaussianRational, ...]]]
    data_kind: str


def parse_certificate(data: Any) -> ParsedCertificate:
    top = _object(data, "input")
    version = _integer(_required(top, "schema_version", "input"), "schema_version")
    if version != 1:
        raise CertificateFormatError("only schema_version 1 is supported")
    data_kind = _nonempty_name(
        _required(top, "data_kind", "input"), "data_kind"
    )
    parameters = _object(_required(top, "parameters", "input"), "parameters")
    modulus = _integer(_required(parameters, "q", "parameters"), "parameters.q", 1)
    residue = _integer(_required(parameters, "a", "parameters"), "parameters.a", 0)
    if residue >= modulus:
        raise CertificateFormatError("parameters.a must be the least nonnegative residue")
    if math.gcd(modulus, residue) != 1:
        raise CertificateFormatError("parameters.a must be coprime to parameters.q")
    bound = _integer(_required(parameters, "D", "parameters"), "parameters.D", 0)
    margin_denominator = _integer(
        _required(parameters, "B", "parameters"), "parameters.B", 1
    )
    derivative_cap = _integer(
        _required(parameters, "M", "parameters"), "parameters.M", 0
    )
    slots = _name_list(_required(top, "required_slots", "input"), "required_slots")
    node_ids = _name_list(
        _required(top, "required_node_ids", "input"), "required_node_ids"
    )

    nodes: dict[str, GaussianRational] = {}
    for i, item in enumerate(_array(_required(top, "nodes", "input"), "nodes")):
        location = f"nodes[{i}]"
        obj = _object(item, location)
        node_id = _nonempty_name(_required(obj, "id", location), f"{location}.id")
        if node_id in nodes:
            raise CertificateFormatError(f"duplicate node {node_id!r}")
        nodes[node_id] = parse_gaussian(_required(obj, "z", location), f"{location}.z")
    if set(nodes) != set(node_ids):
        missing = sorted(set(node_ids) - set(nodes))
        extra = sorted(set(nodes) - set(node_ids))
        raise CertificateFormatError(f"node coverage mismatch: missing={missing}, extra={extra}")

    primes = candidate_primes(modulus, residue, bound)
    tables: dict[int, dict[str, tuple[GaussianRational, ...]]] = {}
    candidate_records = _array(_required(top, "candidates", "input"), "candidates")
    for i, item in enumerate(candidate_records):
        location = f"candidates[{i}]"
        obj = _object(item, location)
        prime = _integer(_required(obj, "d", location), f"{location}.d", 2)
        if prime in tables:
            raise CertificateFormatError(f"duplicate candidate d={prime}")
        slot_tables: dict[str, tuple[GaussianRational, ...]] = {}
        records = _array(_required(obj, "tables", location), f"{location}.tables")
        for j, record in enumerate(records):
            table_location = f"{location}.tables[{j}]"
            table = _object(record, table_location)
            slot = _nonempty_name(
                _required(table, "slot", table_location), f"{table_location}.slot"
            )
            if slot in slot_tables:
                raise CertificateFormatError(f"duplicate slot {slot!r} for d={prime}")
            coefficient_data = _array(
                _required(table, "coefficients_ascending", table_location),
                f"{table_location}.coefficients_ascending",
            )
            if not coefficient_data:
                raise CertificateFormatError(
                    f"{table_location}.coefficients_ascending must not be empty"
                )
            slot_tables[slot] = tuple(
                parse_gaussian(coefficient, f"{table_location}.coefficients_ascending[{k}]")
                for k, coefficient in enumerate(coefficient_data)
            )
        if set(slot_tables) != set(slots):
            missing = sorted(set(slots) - set(slot_tables))
            extra = sorted(set(slot_tables) - set(slots))
            raise CertificateFormatError(
                f"slot coverage mismatch for d={prime}: missing={missing}, extra={extra}"
            )
        tables[prime] = slot_tables

    # Validate all candidate records before selection. A missing earlier
    # candidate must never silently be treated as a failed test.
    if set(tables) != set(primes):
        missing = sorted(set(primes) - set(tables))
        extra = sorted(set(tables) - set(primes))
        raise CertificateFormatError(
            f"candidate coverage mismatch: missing={missing}, extra={extra}"
        )
    return ParsedCertificate(
        modulus, residue, bound, margin_denominator, derivative_cap,
        slots, node_ids, nodes, primes, tables, data_kind
    )


def select_first_prime(data: Any) -> dict[str, Any]:
    certificate = parse_certificate(data)
    candidate_reports: list[dict[str, Any]] = []
    selected: int | None = None
    for prime in certificate.primes:
        rows: list[dict[str, Any]] = []
        for slot in certificate.slots:
            for node_id in certificate.node_ids:
                value, derivative = horner_value_and_derivative(
                    certificate.tables[prime][slot], certificate.nodes[node_id]
                )
                margin_test = lower_comparison(value, 2, certificate.margin_denominator)
                slope_test = derivative_comparison(derivative, certificate.derivative_cap)
                rows.append({
                    "slot": slot,
                    "node_id": node_id,
                    "value": value.json_value(),
                    "derivative": derivative.json_value(),
                    "margin_test": margin_test,
                    "slope_test": slope_test,
                    "passed": margin_test["passed"] and slope_test["passed"],
                })
        passed = all(row["passed"] for row in rows)
        candidate_reports.append({"d": prime, "passed": passed, "rows": rows})
        if passed:
            selected = prime
            break

    evaluated = [candidate["d"] for candidate in candidate_reports]
    return {
        "schema_version": 1,
        "data_kind": certificate.data_kind,
        "evidence_scope": "Exact finite checks on the supplied polynomials only; no analytic or PRA existence claim.",
        "parameters": {
            "q": certificate.modulus, "a": certificate.residue, "D": certificate.bound,
            "B": certificate.margin_denominator, "M": certificate.derivative_cap,
        },
        "tested_margin": {"numerator": 2, "denominator": certificate.margin_denominator},
        "all_candidate_records_present": True,
        "all_required_slots_present": True,
        "all_required_nodes_present": True,
        "selected_prime": selected,
        "status": "found" if selected is not None else "no_passing_prime",
        "candidates_evaluated": evaluated,
        "candidates_not_evaluated": [p for p in certificate.primes if p not in evaluated],
        "candidate_reports": candidate_reports,
    }


def _unique_json_object(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    result: dict[str, Any] = {}
    for key, value in pairs:
        if key in result:
            raise CertificateFormatError(f"duplicate JSON object key {key!r}")
        result[key] = value
    return result


def loads_certificate(text: str) -> Any:
    try:
        return json.loads(text, object_pairs_hook=_unique_json_object)
    except json.JSONDecodeError as error:
        raise CertificateFormatError(f"invalid JSON: {error}") from error


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="JSON file containing every required finite table")
    parser.add_argument("--output", type=Path, help="write the exact audit report to this path")
    args = parser.parse_args(argv)
    try:
        report = select_first_prime(loads_certificate(args.input.read_text(encoding="utf-8")))
        serialized = json.dumps(report, indent=2, ensure_ascii=True) + "\n"
        if args.output is None:
            sys.stdout.write(serialized)
        else:
            args.output.write_text(serialized, encoding="utf-8")
            print(f"status={report['status']} selected_prime={report['selected_prime']}")
        return 0 if report["selected_prime"] is not None else 1
    except (CertificateFormatError, OSError) as error:
        print(f"certificate error: {error}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())

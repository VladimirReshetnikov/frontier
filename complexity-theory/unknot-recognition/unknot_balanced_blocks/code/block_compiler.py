"""Exact balanced-underpass SU(2) formula compiler.

This is the reduction to real feasibility, NOT an implementation of Renegar's
decision algorithm. The command-line entry point accepts only a validated
planar one-component diagram (see diagram.py). A returned formula is not a
knot verdict. An optional Wolfram Language export uses exact Resolve; no
singly-exponential performance guarantee is claimed for that CAS command.
"""
from __future__ import annotations

import argparse
import json
from dataclasses import dataclass
from pathlib import Path
from typing import Sequence


@dataclass
class Poly:
    """Sparse polynomial with integer coefficients in a fixed ordered ring."""
    variables: int
    terms: dict[tuple[int, ...], int]

    @classmethod
    def constant(cls, variables: int, value: int) -> "Poly":
        return cls(variables, {(0,) * variables: value} if value else {})

    @classmethod
    def variable(cls, variables: int, index: int) -> "Poly":
        exponents = [0] * variables
        exponents[index] = 1
        return cls(variables, {tuple(exponents): 1})

    def __add__(self, other: "Poly") -> "Poly":
        if self.variables != other.variables:
            raise ValueError("different polynomial rings")
        result = dict(self.terms)
        for monomial, coefficient in other.terms.items():
            value = result.get(monomial, 0) + coefficient
            if value:
                result[monomial] = value
            else:
                result.pop(monomial, None)
        return Poly(self.variables, result)

    def __neg__(self) -> "Poly":
        return Poly(self.variables, {m: -c for m, c in self.terms.items()})

    def __sub__(self, other: "Poly") -> "Poly":
        return self + (-other)

    def __mul__(self, other: "Poly") -> "Poly":
        if self.variables != other.variables:
            raise ValueError("different polynomial rings")
        result: dict[tuple[int, ...], int] = {}
        for a, ca in self.terms.items():
            for b, cb in other.terms.items():
                monomial = tuple(x + y for x, y in zip(a, b))
                result[monomial] = result.get(monomial, 0) + ca * cb
        return Poly(self.variables, {m: c for m, c in result.items() if c})

    @property
    def degree(self) -> int:
        return max((sum(m) for m in self.terms), default=0)

    @property
    def coefficient_bits(self) -> int:
        return max((abs(c).bit_length() for c in self.terms.values()), default=0)

    def evaluate(self, values: Sequence):
        if len(values) != self.variables:
            raise ValueError("incorrect assignment length")
        total = 0
        for monomial, coefficient in self.terms.items():
            term = coefficient
            for value, exponent in zip(values, monomial):
                if exponent:
                    term *= value ** exponent
            total += term
        return total

    def to_json(self) -> list:
        return [[coefficient, list(monomial)]
                for monomial, coefficient in sorted(self.terms.items())]

    def wolfram(self, names: Sequence[str]) -> str:
        if not self.terms:
            return "0"
        terms = []
        for monomial, coefficient in sorted(self.terms.items()):
            factors = [str(coefficient)]
            factors.extend(name if exponent == 1 else f"{name}^{exponent}"
                           for name, exponent in zip(names, monomial) if exponent)
            terms.append("(" + "*".join(factors) + ")")
        return "+".join(terms)


def qmul(p, q):
    """Hamilton product; works both for Poly and exact numeric scalars."""
    a, b, c, d = p
    e, f, g, h = q
    return (a*e - b*f - c*g - d*h,
            a*f + b*e + c*h - d*g,
            a*g - b*h + c*e + d*f,
            a*h + b*g - c*f + d*e)


def qconj(p):
    return p[0], -p[1], -p[2], -p[3]


def block_count(lengths: Sequence[int], block_length: int) -> int:
    if type(block_length) is not int or block_length < 1 or any(type(x) is not int or x < 1 for x in lengths):
        raise ValueError("positive integer underpass lengths and block length required")
    return sum((x + block_length - 1) // block_length for x in lengths)


def choose_block_length(lengths: Sequence[int]) -> dict:
    """Minimize the unshortened degree-dimension proxy using exact integers.

    (2*lambda+2)^r is compared exactly, not through floating point logarithms.
    This optimizes only chain checkpointing with no word simplification.
    """
    if not lengths:
        return {"lambda": 1, "r": 0, "proxy_integer": 1}
    if any(type(x) is not int or x < 1 for x in lengths):
        raise ValueError("underpasses must be nonempty")
    best = None
    for block_length in range(1, max(lengths) + 1):
        count = block_count(lengths, block_length)
        candidate = ((2 * block_length + 2) ** count, block_length, count)
        if best is None or candidate < best:
            best = candidate
    proxy, block_length, count = best
    return {"lambda": block_length, "r": count, "proxy_integer": proxy}


@dataclass
class Formula:
    n: int
    b: int
    block_length: int
    quaternion_count: int
    blocks: list[dict]
    F: Poly
    G: Poly

    def metadata(self) -> dict:
        return {
            "crossings": self.n, "displayed_overpasses": self.b,
            "block_length": self.block_length,
            "quaternion_variables": self.quaternion_count,
            "real_variables": self.F.variables,
            "degree_bound": 2 * self.block_length + 2,
            "actual_F_degree": self.F.degree, "actual_G_degree": self.G.degree,
            "F_monomials": len(self.F.terms), "G_monomials": len(self.G.terms),
            "max_coefficient_bits": max(self.F.coefficient_bits, self.G.coefficient_bits),
            "query": "exists real variables: F = 0 and G > 0",
            "satisfiable_means": "KNOTTED", "unsatisfiable_means": "UNKNOT",
            "solver_executed": False,
        }

    def to_json(self) -> dict:
        return {"metadata": self.metadata(), "blocks": self.blocks,
                "variable_order": [f"x{i}" for i in range(self.F.variables)],
                "polynomial_format": "[integer coefficient, exponent vector]",
                "F": self.F.to_json(), "G": self.G.to_json()}

    def wolfram(self) -> str:
        names = [f"x{i}" for i in range(self.F.variables)]
        variables = "{" + ",".join(names) + "}"
        formula = "f == 0 && g > 0"
        query = f"Exists[{variables}, {formula}]" if names else formula
        return ("(* Exact optional CAS backend. This file does not establish the\n"
                "   Renegar complexity guarantee for Wolfram Resolve. *)\n"
                + ("ClearAll[" + ",".join(names) + "];\n" if names else "")
                + "f = " + self.F.wolfram(names) + ";\n"
                + "g = " + self.G.wolfram(names) + ";\n"
                + f"answer = Resolve[{query}, Reals];\n"
                + 'Which[TrueQ[answer], Print["KNOTTED"],\n'
                + '      TrueQ[Not[answer]], Print["UNKNOT"],\n'
                + '      True, Print["UNKNOWN: exact real feasibility did not finish"]];\n')


def compile_bridge_data(data: dict, block_length: int | None = None) -> Formula:
    """Compile exact bridge relations.

    For knot semantics `data` MUST come from diagram.extract_bridge_data.
    Arbitrary lists of conjugations do not certify a classical knot group.
    The low-level function is also useful for testing algebraic presentations.
    """
    n, b, underpasses = data["n"], data["b"], data["underpasses"]
    if type(n) is not int or type(b) is not int or n < 0 or b < 0:
        raise ValueError("crossing and bridge counts must be nonnegative integers")
    if n == 0:
        if b != 0 or underpasses:
            raise ValueError("invalid crossing-free data")
        zero = Poly.constant(0, 0)
        return Formula(0, 0, 1, 0, [], zero, zero)
    lengths = [len(word) for word in underpasses]
    if len(lengths) != b or sum(lengths) != n or any(x < 1 for x in lengths):
        raise ValueError("inconsistent bridge data")
    for word in underpasses:
        for seed, sign in word:
            if type(seed) is not int or not 0 <= seed < b or type(sign) is not int or sign not in (-1, 1):
                raise ValueError("invalid signed meridian letter")
    if block_length is None:
        block_length = choose_block_length(lengths)["lambda"]
    r = block_count(lengths, block_length)
    k = 4 * r
    zero, one = Poly.constant(k, 0), Poly.constant(k, 1)
    quaternions = [tuple(Poly.variable(k, 4*i+j) for j in range(4)) for i in range(r)]
    blocks, residuals = [], []
    for quaternion in quaternions:
        norm = zero
        for coordinate in quaternion:
            norm = norm + coordinate * coordinate
        residuals.append(norm - one)
    next_checkpoint = b
    for i, word in enumerate(underpasses):
        current = i
        for start in range(0, len(word), block_length):
            letters = word[start:start + block_length]
            last = start + block_length >= len(word)
            target = (i + 1) % b if last else next_checkpoint
            if not last:
                next_checkpoint += 1
            W = (one, zero, zero, zero)
            for seed, sign in letters:
                letter = quaternions[seed]
                if sign == -1:
                    letter = qconj(letter)
                W = qmul(letter, W)  # reverse of traversal order
            left = qmul(quaternions[target], W)
            right = qmul(W, quaternions[current])
            residuals.extend(a - z for a, z in zip(left, right))
            blocks.append({"underpass": i, "start": current, "end": target,
                           "traversal_letters": [list(x) for x in letters]})
            current = target
    if next_checkpoint != r:
        raise AssertionError("checkpoint count disagrees with proof")
    F = zero
    for residual in residuals:
        F = F + residual * residual
    G = zero
    for i in range(1, b):
        for a, z in zip(quaternions[i], quaternions[0]):
            difference = a - z
            G = G + difference * difference
    return Formula(n, b, block_length, r, blocks, F, G)


def main() -> None:
    from diagram import extract_bridge_data
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("diagram", type=Path)
    parser.add_argument("--lambda", dest="block_length", type=int)
    parser.add_argument("--json", dest="json_output", type=Path)
    parser.add_argument("--wolfram", dest="wolfram_output", type=Path)
    args = parser.parse_args()
    source = json.loads(args.diagram.read_text())
    data = extract_bridge_data(source)
    formula = compile_bridge_data(data, args.block_length)
    if args.json_output:
        args.json_output.write_text(json.dumps(formula.to_json(), indent=2) + "\n")
    if args.wolfram_output:
        args.wolfram_output.write_text(formula.wolfram())
    print(json.dumps(formula.metadata(), indent=2))


if __name__ == "__main__":
    main()

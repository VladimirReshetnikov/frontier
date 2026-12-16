"""Exact finite certificates and serial bilinear evaluation.

This is a small-instance research checker. It does not implement the imported
universal asymptotic-rank theorem or a practical algorithm at its exponent.
Only the standard library is required.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from itertools import product
from math import gcd, prod
import json
from pathlib import Path


def fraction(value):
    if isinstance(value, str):
        return Fraction(value)
    return Fraction(value)


def as_json_number(value):
    value = fraction(value)
    return value.numerator if value.denominator == 1 else str(value)


@dataclass(frozen=True)
class RankTerm:
    left: tuple
    right: tuple
    output: tuple


@dataclass(frozen=True)
class Certificate:
    name: str
    dimension: int
    target: tuple
    terms: tuple

    @property
    def rank_bound(self):
        return len(self.terms)

    @classmethod
    def from_dict(cls, data):
        dimension = int(data["dimension"])
        if dimension < 1:
            raise ValueError("The dimension must be positive.")
        target = tuple(tuple(tuple(map(fraction, zs)) for zs in ys)
                       for ys in data["tensor"])
        terms = tuple(RankTerm(*(tuple(map(fraction, term[axis]))
                                for axis in ("left", "right", "output")))
                      for term in data["terms"])
        result = cls(str(data["name"]), dimension, target, terms)
        result.validate()
        return result

    @classmethod
    def load(cls, path):
        return cls.from_dict(json.loads(Path(path).read_text()))

    def to_dict(self):
        return {"name": self.name, "dimension": self.dimension,
                "tensor": [[[as_json_number(v) for v in zs] for zs in ys]
                           for ys in self.target],
                "terms": [{axis: list(map(as_json_number, getattr(term, axis)))
                           for axis in ("left", "right", "output")}
                          for term in self.terms]}

    def validate(self):
        d = self.dimension
        if len(self.target) != d or any(len(row) != d for row in self.target):
            raise ValueError("Wrong target tensor dimensions.")
        if any(len(zs) != d for ys in self.target for zs in ys):
            raise ValueError("Wrong target tensor dimensions.")
        for term in self.terms:
            if any(len(getattr(term, axis)) != d
                   for axis in ("left", "right", "output")):
                raise ValueError("Wrong factor dimensions.")
        for x, y, z in product(range(d), repeat=3):
            actual = sum((term.left[x] * term.right[y] * term.output[z]
                          for term in self.terms), Fraction(0))
            if actual != self.target[x][y][z]:
                raise ValueError(f"Invalid certificate at {(x, y, z)}: "
                                 f"{actual} != {self.target[x][y][z]}")
        return True


def slice_certificate(target, name="explicit slice fallback"):
    """A universally valid rank <= d^2 certificate, without a fast-rank claim."""
    d = len(target)
    terms = []
    for x, y in product(range(d), repeat=2):
        if not any(target[x][y]):
            continue
        left = tuple(Fraction(int(i == x)) for i in range(d))
        right = tuple(Fraction(int(i == y)) for i in range(d))
        terms.append(RankTerm(left, right, tuple(map(fraction, target[x][y]))))
    result = Certificate(name, d,
                         tuple(tuple(tuple(map(fraction, zs)) for zs in ys)
                               for ys in target), tuple(terms))
    result.validate()
    return result


class RationalRing:
    zero = Fraction(0)

    @staticmethod
    def convert(value):
        return fraction(value)

    @staticmethod
    def add(left, right):
        return left + right

    @staticmethod
    def mul(left, right):
        return left * right


def is_prime(value):
    if value < 2:
        return False
    divisor = 2
    while divisor * divisor <= value:
        if value % divisor == 0:
            return False
        divisor += 1
    return True


class PrimePowerRing:
    """Residues mod p^(2^t), with geometric Newton denominator lifting.

    Python integers are used to check the identities; their implementation is
    not claimed to realize the paper's asymptotic multiplication bound.
    """

    zero = 0

    def __init__(self, prime, minimum_bits):
        if not is_prime(prime):
            raise ValueError("prime must be prime")
        if minimum_bits < 1:
            raise ValueError("minimum_bits must be positive")
        self.prime = prime
        self.moduli = [prime]
        while self.moduli[-1].bit_length() < minimum_bits:
            self.moduli.append(self.moduli[-1] ** 2)
        self.modulus = self.moduli[-1]
        self.inverses = {}

    def inverse(self, denominator):
        denominator = int(denominator)
        if gcd(denominator, self.prime) != 1:
            raise ValueError("A certificate denominator is not a unit.")
        if denominator in self.inverses:
            return self.inverses[denominator]
        residues = [0] * len(self.moduli)
        residues[-1] = denominator % self.modulus
        for i in range(len(residues) - 2, -1, -1):
            residues[i] = residues[i + 1] % self.moduli[i]
        value = pow(residues[0], -1, self.prime)
        for modulus, residue in zip(self.moduli[1:], residues[1:]):
            value = value * (2 - residue * value) % modulus
        if denominator * value % self.modulus != 1:
            raise AssertionError("Newton inversion failed.")
        self.inverses[denominator] = value
        return value

    def convert(self, value):
        value = fraction(value)
        return value.numerator * self.inverse(value.denominator) % self.modulus

    def add(self, left, right):
        return (left + right) % self.modulus

    def mul(self, left, right):
        return left * right % self.modulus

    def centered(self, value):
        value %= self.modulus
        return value - self.modulus if 2 * value > self.modulus else value


@dataclass
class Metrics:
    live_array_entries: int = 0
    peak_array_entries: int = 0
    additions: int = 0
    multiplications: int = 0
    recursive_calls: int = 0

    def allocate(self, count):
        self.live_array_entries += count
        self.peak_array_entries = max(self.peak_array_entries,
                                      self.live_array_entries)

    def release(self, count):
        self.live_array_entries -= count
        if self.live_array_entries < 0:
            raise AssertionError("Logical allocation accounting underflow.")


def evaluate_product(certificates, left, right, ring=None):
    """Apply a product of certified tensors by serial rank recursion.

    Metrics count input, output and recursive numeric-array entries. They omit
    coefficient tables, Python object overhead and scalar temporaries.
    """
    ring = ring or RationalRing()
    certificates = tuple(certificates)
    size = prod(c.dimension for c in certificates)
    if len(left) != size or len(right) != size:
        raise ValueError("Input length does not match factor dimensions.")
    numeric = [tuple(RankTerm(*(tuple(ring.convert(v) for v in getattr(term, axis))
                              for axis in ("left", "right", "output")))
                     for term in cert.terms)
               for cert in certificates]
    metrics = Metrics()
    metrics.allocate(2 * size)
    left = [ring.convert(v) for v in left]
    right = [ring.convert(v) for v in right]

    def add(a, b):
        metrics.additions += 1
        return ring.add(a, b)

    def mul(a, b):
        metrics.multiplications += 1
        return ring.mul(a, b)

    def recurse(level, a, b):
        metrics.recursive_calls += 1
        length = len(a)
        result = [ring.zero] * length
        metrics.allocate(length)
        if level == len(certificates):
            result[0] = mul(a[0], b[0])
            return result
        d = certificates[level].dimension
        tail = length // d
        for term in numeric[level]:
            aa = [ring.zero] * tail
            bb = [ring.zero] * tail
            metrics.allocate(2 * tail)
            for x in range(d):
                for i in range(tail):
                    if term.left[x] != ring.zero:
                        aa[i] = add(aa[i], mul(term.left[x], a[x * tail + i]))
                    if term.right[x] != ring.zero:
                        bb[i] = add(bb[i], mul(term.right[x], b[x * tail + i]))
            child = recurse(level + 1, aa, bb)
            for z in range(d):
                if term.output[z] == ring.zero:
                    continue
                for i in range(tail):
                    j = z * tail + i
                    result[j] = add(result[j], mul(term.output[z], child[i]))
            metrics.release(3 * tail)
        return result

    result = recurse(0, left, right)
    if metrics.live_array_entries != 3 * size:
        raise AssertionError("Logical arrays were not released correctly.")
    return result, metrics


def decode(index, dimensions):
    result = [0] * len(dimensions)
    for i in range(len(dimensions) - 1, -1, -1):
        result[i] = index % dimensions[i]
        index //= dimensions[i]
    return tuple(result)


def encode(indices, dimensions):
    value = 0
    for index, dimension in zip(indices, dimensions):
        value = value * dimension + index
    return value


def permute_axes(vector, dimensions, order):
    if sorted(order) != list(range(len(dimensions))):
        raise ValueError("order is not a permutation")
    new_dimensions = tuple(dimensions[i] for i in order)
    result = [None] * len(vector)
    for old_index, value in enumerate(vector):
        old_digits = decode(old_index, dimensions)
        new_index = encode(tuple(old_digits[i] for i in order), new_dimensions)
        result[new_index] = value
    return result


def direct_product(certificates, left, right):
    dimensions = tuple(c.dimension for c in certificates)
    size = prod(dimensions)
    digits = [decode(i, dimensions) for i in range(size)]
    result = [Fraction(0)] * size
    for x, y, z in product(range(size), repeat=3):
        coefficient = prod((cert.target[digits[x][i]][digits[y][i]][digits[z][i]]
                            for i, cert in enumerate(certificates)),
                           start=Fraction(1))
        result[z] += fraction(left[x]) * fraction(right[y]) * coefficient
    return result


@dataclass(frozen=True)
class Automaton:
    alphabet: int
    states: int
    initial: tuple
    final: tuple
    matrices: dict

    def kernel(self, x, y, z):
        if not (len(x) == len(y) == len(z)):
            raise ValueError("Tracks have different lengths.")
        row = tuple(map(fraction, self.initial))
        for letters in zip(x, y, z):
            matrix = self.matrices[letters]
            row = tuple(sum((row[p] * fraction(matrix[p][s])
                             for p in range(self.states)), Fraction(0))
                        for s in range(self.states))
        return sum((row[p] * fraction(self.final[p])
                    for p in range(self.states)), Fraction(0))

    def block_tensor(self, length, start, finish):
        d = self.alphabet ** length
        words = [decode(i, (self.alphabet,) * length) for i in range(d)]
        initial = tuple(int(i == start) for i in range(self.states))
        final = tuple(int(i == finish) for i in range(self.states))
        restricted = Automaton(self.alphabet, self.states, initial, final,
                               self.matrices)
        return tuple(tuple(tuple(restricted.kernel(x, y, z) for z in words)
                           for y in words) for x in words)


@dataclass(frozen=True)
class BoundaryPlan:
    length: int
    block_lengths: tuple
    alphabet: int
    states: int

    @property
    def dimension(self):
        return self.alphabet ** self.length

    @property
    def boundary_assignments(self):
        return self.states ** (len(self.block_lengths) + 1)

    def summary(self):
        return {"word_length": self.length,
                "block_lengths": list(self.block_lengths),
                "array_dimension": self.dimension,
                "boundary_assignments_before_zero_filtering": self.boundary_assignments,
                "rank_engine": "exact supplied certificates or explicit d^2 slice fallback"}


def compile_boundary_plan(machine, length, block_length):
    if length < 0 or block_length < 1:
        raise ValueError("Invalid lengths.")
    full, remainder = divmod(length, block_length)
    lengths = (block_length,) * full + ((remainder,) if remainder else ())
    return BoundaryPlan(length, lengths, machine.alphabet, machine.states)


def evaluate_automaton_blocked(machine, plan, left, right,
                               certificates=None, ring=None, group_equal=True):
    """Exact boundary conditioning with a finite certificate cache.

    Supplied certificate keys are (block_length,start_state,end_state).
    Every supplied tensor is checked against the actual contracted block.
    Missing keys use a d^2 slice decomposition, not a fast-rank heuristic.
    """
    if (plan.alphabet, plan.states) != (machine.alphabet, machine.states):
        raise ValueError("Plan does not match automaton.")
    ring = ring or RationalRing()
    cache = {}
    supplied = certificates or {}
    n = plan.dimension
    if len(left) != n or len(right) != n:
        raise ValueError("Incorrect vector length.")
    result = [ring.zero] * n
    dimensions = tuple(machine.alphabet ** length for length in plan.block_lengths)
    branches = 0
    peak_entries = 0
    ranks = {}
    for boundary in product(range(machine.states), repeat=len(dimensions) + 1):
        scale = fraction(machine.initial[boundary[0]]) * fraction(machine.final[boundary[-1]])
        if not scale:
            continue
        branches += 1
        keys = tuple((length, boundary[i], boundary[i + 1])
                     for i, length in enumerate(plan.block_lengths))
        for key in keys:
            if key not in cache:
                target = machine.block_tensor(*key)
                cert = supplied.get(key) or slice_certificate(target, f"block {key}")
                cert.validate()
                if cert.target != target:
                    raise ValueError("Supplied block certificate has the wrong target.")
                cache[key] = cert
                ranks[str(key)] = cert.rank_bound
        order = tuple(sorted(range(len(keys)), key=lambda i: keys[i])) if group_equal else tuple(range(len(keys)))
        a = permute_axes(left, dimensions, order)
        b = permute_axes(right, dimensions, order)
        child, metrics = evaluate_product(tuple(cache[keys[i]] for i in order), a, b, ring)
        inverse = tuple(order.index(i) for i in range(len(order)))
        original = permute_axes(child, tuple(dimensions[i] for i in order), inverse)
        scale_residue = ring.convert(scale)
        for i in range(n):
            result[i] = ring.add(result[i], ring.mul(scale_residue, original[i]))
        peak_entries = max(peak_entries, metrics.peak_array_entries)
    return result, {**plan.summary(), "processed_boundary_assignments": branches,
                    "block_rank_bounds": ranks,
                    "max_recursive_array_entries": peak_entries}


def direct_automaton(machine, length, left, right):
    n = machine.alphabet ** length
    words = [decode(i, (machine.alphabet,) * length) for i in range(n)]
    result = [Fraction(0)] * n
    for x, y, z in product(range(n), repeat=3):
        result[z] += (fraction(left[x]) * fraction(right[y]) *
                      machine.kernel(words[x], words[y], words[z]))
    return result


def carry_machine(forbid_adjacent=False):
    """Binary addition, low bit first, optionally no consecutive carry bits.

    Final carry is unrestricted, so output is the sum modulo 2^n.
    """
    matrices = {}
    for x, y, z in product(range(2), repeat=3):
        matrix = [[0, 0], [0, 0]]
        for carry in range(2):
            total = x + y + carry
            next_carry = total // 2
            if total % 2 == z and not (forbid_adjacent and carry and next_carry):
                matrix[carry][next_carry] = 1
        matrices[x, y, z] = tuple(map(tuple, matrix))
    return Automaton(2, 2, (1, 0), (1, 1), matrices)


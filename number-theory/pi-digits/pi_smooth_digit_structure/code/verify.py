#!/usr/bin/env python3
"""Exact finite checks for pi smooth-multiplier and mixed-radix research.

Python 3 standard library only.  No floating-point approximation of pi is used.
Machin's identity and alternating arctangent-series bounds certify a rational
interval.  Every reported digit/signature floor is agreed by both endpoints.
Finite results do not certify any asymptotic theorem.
"""

from __future__ import annotations

import argparse
from collections import defaultdict
from itertools import combinations_with_replacement
import hashlib
import json
from pathlib import Path


def atan_inverse_interval(q: int, bits: int) -> tuple[int, int, int]:
    """Return integer lo,hi enclosing 2**bits * atan(1/q), and term count."""
    scale = 1 << bits
    lo = hi = 0
    power = q
    k = 0
    while True:
        denominator = (2 * k + 1) * power
        down, remainder = divmod(scale, denominator)
        up = down + bool(remainder)
        if down == 0:
            # The alternating remainder has the next term's sign and magnitude
            # at most that term.  Since it is below one scaled unit, enclose it
            # by [0,1] or [-1,0], without summing any further terms.
            if k % 2:
                lo -= up
            else:
                hi += up
            return lo, hi, k
        if k % 2:
            lo -= up
            hi -= down
        else:
            lo += down
            hi += up
        k += 1
        power *= q * q


class PiInterval:
    def __init__(self, bits: int):
        self.bits = bits
        self.scale = 1 << bits
        low5, high5, terms5 = atan_inverse_interval(5, bits)
        low239, high239, terms239 = atan_inverse_interval(239, bits)
        self.low = 16 * low5 - 4 * high239
        self.high = 16 * high5 - 4 * low239
        self.terms = {"atan_1_5": terms5, "atan_1_239": terms239}
        self.floor_checks = 0
        self.max_multiplier_bits = 0
        assert 3 * self.scale < self.low < self.high < 4 * self.scale

    def floor_multiple(self, multiplier: int) -> int:
        assert multiplier >= 1
        low = (multiplier * self.low) // self.scale
        high = (multiplier * self.high) // self.scale
        if low != high:
            raise ArithmeticError(
                "Interval endpoints disagree on a floor; increase --bits. "
                f"Multiplier has {multiplier.bit_length()} bits."
            )
        self.floor_checks += 1
        self.max_multiplier_bits = max(self.max_multiplier_bits, multiplier.bit_length())
        return low

    def signature(self, multiplier: int, length: int) -> int:
        # floor(2^length {multiplier*pi}) equals this residue exactly.
        return self.floor_multiple(multiplier << length) % (1 << length)

    def certificate(self) -> dict:
        return {
            "method": "Machin identity: pi = 16 atan(1/5) - 4 atan(1/239)",
            "enclosure": "low/2^bits <= pi <= high/2^bits",
            "bits": self.bits,
            "low": str(self.low),
            "high": str(self.high),
            "width_scaled_units": self.high - self.low,
            "terms": self.terms,
            "all_floor_endpoint_checks_passed": True,
            "number_of_floor_checks": self.floor_checks,
            "largest_multiplier_bit_length": self.max_multiplier_bits,
            "guard_bits_beyond_largest_multiplier": self.bits - self.max_multiplier_bits,
        }


def permutation_count(indices: tuple[int, ...]) -> int:
    if len(indices) == 2:
        return 1 if indices[0] == indices[1] else 2
    assert len(indices) == 3
    if indices[0] == indices[2]:
        return 1
    return 3 if indices[0] == indices[1] or indices[1] == indices[2] else 6


def additive_check(pi: PiInterval, length: int, h: int, stride: int) -> dict:
    m = length // stride
    modulus = 1 << length
    values = [pi.signature(1 << (stride * i), length) for i in range(m)]
    # residue -> [ordered multiplicity, unordered-multiset count, first tuple]
    buckets: dict[int, list] = {}
    collision_examples = []
    number_multisets = 0
    minimal_energy_direct = 0
    for indices in combinations_with_replacement(range(m), h):
        number_multisets += 1
        residue = sum(values[i] for i in indices) % modulus
        weight = permutation_count(indices)
        minimal_energy_direct += weight * weight
        if residue in buckets:
            entry = buckets[residue]
            if len(collision_examples) < 12:
                collision_examples.append({
                    "residue": str(residue),
                    "first_multiset": list(entry[2]),
                    "other_multiset": list(indices),
                    "first_ordered_multiplicity": permutation_count(entry[2]),
                    "other_ordered_multiplicity": weight,
                })
            entry[0] += weight
            entry[1] += 1
        else:
            buckets[residue] = [weight, 1, indices]
    energy = sum(entry[0] ** 2 for entry in buckets.values())
    minimum_formula = 2 * m * m - m if h == 2 else 6 * m**3 - 9 * m*m + 4 * m
    assert minimal_energy_direct == minimum_formula
    assert sum(entry[0] for entry in buckets.values()) == m**h
    assert energy >= minimum_formula
    collision_residues = sum(entry[1] > 1 for entry in buckets.values())
    collision_pairs = sum(entry[1] * (entry[1] - 1) // 2 for entry in buckets.values())
    return {
        "n": length,
        "h": h,
        "stride": stride,
        "exponential_base": 1 << stride,
        "m": m,
        "index_convention": "i = 0,...,m-1",
        "B_i_definition": "floor(2^n * fractional_part(2^(stride*i) * pi))",
        "modulus": str(modulus),
        "values": [str(v) for v in values],
        "number_unordered_multisets": number_multisets,
        "number_distinct_sum_residues": len(buckets),
        "nontrivial_collision_residues": collision_residues,
        "pairs_of_distinct_multisets_colliding": collision_pairs,
        "is_B_h_mod_2n": collision_residues == 0,
        "ordered_additive_energy": energy,
        "minimum_ordered_additive_energy": minimum_formula,
        "energy_excess": energy - minimum_formula,
        "collision_examples": collision_examples,
    }


def smooth_23(cap: int) -> list[int]:
    values = []
    a = 1
    while a <= cap:
        v = a
        while v <= cap:
            values.append(v)
            v *= 3
        a *= 2
    values.sort()
    assert len(values) == len(set(values))
    return values


def smooth_signature_check(pi: PiInterval, height_bits: int, length: int) -> dict:
    multipliers = smooth_23(1 << height_bits)
    signatures = defaultdict(list)
    table = []
    for u in multipliers:
        value = pi.signature(u, length)
        signatures[value].append(u)
        table.append([str(u), str(value)])
    collisions = [
        {"signature": str(value), "multipliers": [str(u) for u in us]}
        for value, us in signatures.items() if len(us) > 1
    ]
    return {
        "T": height_bits,
        "multiplier_cap": str(1 << height_bits),
        "signature_bits": length,
        "multiplier_definition": "all distinct 2^a*3^b <= 2^T, a,b >= 0",
        "number_multipliers": len(multipliers),
        "number_distinct_signatures": len(signatures),
        "collision_pairs": sum(len(us) * (len(us) - 1) // 2 for us in signatures.values()),
        "maximum_multiplicity": max(map(len, signatures.values())),
        "collision_groups": collisions,
        "multiplier_signature_table": table,
    }


def longest_repeat(labels: list[tuple[int, int]]) -> dict:
    """Exact suffix sorting + adjacent LCP; overlapping occurrences are allowed."""
    n = len(labels)
    suffix_array = sorted(range(n), key=lambda i: labels[i:])
    best_length = 0
    best_pair = None
    for x, y in zip(suffix_array, suffix_array[1:]):
        length = 0
        while max(x, y) + length < n and labels[x + length] == labels[y + length]:
            length += 1
        if length > best_length:
            best_length = length
            best_pair = sorted([x, y])
    if best_pair:
        x, y = best_pair
        assert labels[x:x+best_length] == labels[y:y+best_length]
        witness = labels[x:x+best_length]
    else:
        witness = []
    return {
        "length": best_length,
        "zero_based_starts": best_pair,
        "witness_radix_digit_pairs": witness,
        "overlaps_allowed": True,
        "algorithm": "sort all suffixes exactly; take maximum adjacent longest common prefix",
    }


def mixed_radix_check(pi: PiInterval, name: str, radices: list[int]) -> dict:
    q = 1
    previous_floor = pi.floor_multiple(1)
    fractional_low = pi.low - previous_floor * pi.scale
    fractional_high = pi.high - previous_floor * pi.scale
    digits = []
    labels = []
    for r in radices:
        q *= r
        current_floor = pi.floor_multiple(q)
        digit = current_floor - r * previous_floor
        assert 0 <= digit < r
        # A second, equivalent exact interval computation follows the digit
        # recurrence x <- r*x - digit directly, checking each floor before it.
        low_digit = r * fractional_low // pi.scale
        high_digit = r * fractional_high // pi.scale
        assert low_digit == high_digit == digit
        fractional_low = r * fractional_low - digit * pi.scale
        fractional_high = r * fractional_high - digit * pi.scale
        assert 0 <= fractional_low <= fractional_high < pi.scale
        previous_floor = current_floor
        digits.append(digit)
        labels.append((r, digit))
    return {
        "schedule": name,
        "N": len(radices),
        "radices": radices,
        "digits": digits,
        "labels_definition": "(radix r_i, digit a_i); indexing starts at i=0",
        "starting_fractional_part": "pi-3",
        "product_of_radices": str(q),
        "product_bit_length": q.bit_length(),
        "all_digits_certified": True,
        "digit_recurrence_verified": True,
        "longest_repeated_labeled_block": longest_repeat(labels),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bits", type=int, default=2048)
    parser.add_argument("--output", type=Path,
                        default=Path(__file__).resolve().parents[1] / "checks" / "finite_results.json")
    parser.add_argument("--skip-256", action="store_true")
    args = parser.parse_args()
    pi = PiInterval(args.bits)
    lengths = [16, 32, 64, 128] + ([] if args.skip_256 else [256])
    additive = [additive_check(pi, n, h, stride) for n in lengths
                for stride, h in ((1, 2), (2, 2), (2, 3))]
    smooth = [smooth_signature_check(pi, t, length) for t in (16, 32, 64) for length in (t, 2*t)]
    n = 1024
    mixed = [
        mixed_radix_check(pi, "alternating 2,3", [2 + (i % 2) for i in range(n)]),
        mixed_radix_check(pi, "Thue-Morse: 2+parity(bit_count(i))", [2 + (i.bit_count() % 2) for i in range(n)]),
    ]
    output = {
        "scope": "Exact finite illustrations only; no asymptotic assertion is numerically verified.",
        "arithmetic": "Python standard library integers only; every floor certified by interval endpoints",
        "pi_certificate": pi.certificate(),
        "additive_checks": additive,
        "smooth_multiplier_signatures": smooth,
        "mixed_radix_checks": mixed,
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(output, indent=2) + "\n")
    print(f"Wrote {args.output}; {pi.floor_checks} certified floors.")
    print("n stride h m distinct_multisets collision_pairs actual_energy minimum_energy")
    for result in additive:
        print(result["n"], result["stride"], result["h"], result["m"], result["number_distinct_sum_residues"],
              result["pairs_of_distinct_multisets_colliding"], result["ordered_additive_energy"],
              result["minimum_ordered_additive_energy"])
    print("T signature_bits smooth_multipliers collision_pairs")
    for result in smooth:
        print(result["T"], result["signature_bits"], result["number_multipliers"], result["collision_pairs"])
    for result in mixed:
        repeat = result["longest_repeated_labeled_block"]
        print(result["schedule"], "longest labeled repeat", repeat["length"], "at", repeat["zero_based_starts"])
    print("SHA256", hashlib.sha256(args.output.read_bytes()).hexdigest())


if __name__ == "__main__":
    main()

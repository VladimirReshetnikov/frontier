#!/usr/bin/env python3
"""Exact finite edit-distance certificates for the binary digits of pi.

The digit enclosure is recomputed by fixed-point integer bounds for Machin's
identity; the attached 65,536-bit prefix is only an independent comparison.
All comparisons use actual strings, with no probabilistic fingerprints.

The certificate lemma is elementary: every disjoint source piece which
cannot occur in a comparison word must contain an edit in every alignment.
This file does not verify CPST or any assertion about infinitely many digits.
"""
from __future__ import annotations

import argparse
from fractions import Fraction
import hashlib
import json
from math import gcd
from pathlib import Path


def atan_interval(m: int, precision: int) -> tuple[int, int, int]:
    """Integer bounds in units 2**(-precision), including rounding and tail."""
    q = (1 << precision) // m
    lower = upper = k = 0
    while True:
        term = q // (2 * k + 1)
        if term == 0:
            if k % 2:
                lower -= 1
            else:
                upper += 1
            return lower, upper, k
        if k % 2:
            lower -= term + 1
            upper -= term
        else:
            lower += term
            upper += term + 1
        q //= m * m
        k += 1


def check_machin_identity() -> None:
    z = (Fraction(1), Fraction(0))
    for v in [(Fraction(1), Fraction(1, 5))] * 4 + [(Fraction(1), Fraction(-1, 239))]:
        z = (z[0] * v[0] - z[1] * v[1], z[0] * v[1] + z[1] * v[0])
    assert z[0] == z[1] > 0
    # The angle 4 atan(1/5)-atan(1/239) lies strictly between 0 and pi/2.
    assert 4 * (Fraction(1, 5) - Fraction(1, 375)) - Fraction(1, 239) > 0


def certify_pi(count: int) -> tuple[str, dict]:
    check_machin_identity()
    guard = 64
    while True:
        precision = count + guard
        a0, a1, na = atan_interval(5, precision)
        c0, c1, nc = atan_interval(239, precision)
        lower, upper = 16 * a0 - 4 * c1, 16 * a1 - 4 * c0
        assert 0 < lower < upper
        low_floor, high_floor = lower >> guard, upper >> guard
        if low_floor == high_floor:
            break
        guard += 32
    assert low_floor >> count == 3
    bits = format(low_floor & ((1 << count) - 1), f"0{count}b")
    return bits, {
        "method": "Machin identity, exact termwise integer enclosures and alternating remainder",
        "fractional_bits": count,
        "denominator_power_of_two": precision,
        "lower_numerator_hex": format(lower, "x"),
        "upper_numerator_hex": format(upper, "x"),
        "scaled_interval_width": upper - lower,
        "guard_bits": guard,
        "atan_1_5_terms": na,
        "atan_1_239_terms": nc,
        "endpoint_quotients_equal": True,
        "binary_digits_sha256": hashlib.sha256(bits.encode()).hexdigest(),
    }


def factor_count(word: str, width: int) -> int:
    return len({word[i:i + width] for i in range(len(word) - width + 1)})


def earliest_piece(bits: str, start: int, slope: int, max_width: int) -> tuple[int, int, int] | None:
    """Earliest endpoint having >slope*t distinct t-factors, for some t."""
    n = len(bits)
    best_stop = n + 1
    answer = None
    for width in range(1, max_width + 1):
        wanted = slope * width + 1
        if (1 << width) < wanted:
            continue
        if start + width + wanted - 1 >= best_stop:
            continue
        seen = set()
        for pos in range(start, min(n, best_stop - 1) - width + 1):
            seen.add(bits[pos:pos + width])
            if len(seen) == wanted:
                best_stop = pos + width
                answer = best_stop, width, wanted
                break
    return answer


def linear_complexity_certificate(bits: str, slope: int, max_width: int = 32) -> dict:
    pieces = []
    start = 0
    while start < len(bits):
        witness = earliest_piece(bits, start, slope, max_width)
        if witness is None:
            break
        stop, width, count = witness
        pieces.append([start, stop, width, count])
        start = stop
    # Verify the receipt from scratch rather than trusting the search's state.
    previous_stop = 0
    for left, right, width, count in pieces:
        assert previous_stop <= left < right <= len(bits)
        assert factor_count(bits[left:right], width) == count > slope * width
        previous_stop = right
    return {
        "comparison_hypothesis": f"p_v(t) <= {slope}*t for every width t used below",
        "slope": slope,
        "prefix_length": len(bits),
        "edit_distance_lower_bound": len(pieces),
        "covered_prefix_length": start,
        "used_widths": sorted({piece[2] for piece in pieces}),
        "piece_columns": ["start_inclusive", "stop_exclusive", "width", "distinct_factors"],
        "pieces": pieces,
    }


def all_factors_distinct(bits: str, width: int, last_start: int | None = None) -> bool:
    if last_start is None:
        last_start = len(bits) - width
    assert 0 <= last_start <= len(bits) - width
    return len({bits[i:i + width] for i in range(last_start + 1)}) == last_start + 1


def single_scale_hierarchy_certificate(bits: str, scale: int, templates: int) -> dict:
    assert all_factors_distinct(bits, scale)
    # Minimum over every phase; an initial incomplete block is allowed.
    blocks_by_phase = [max(0, (len(bits) - phase) // scale) for phase in range(scale)]
    complete = min(blocks_by_phase)
    return {
        "prefix_length": len(bits),
        "scale": scale,
        "templates": templates,
        "all_target_factors_distinct": True,
        "last_checked_start": len(bits) - scale,
        "minimum_complete_comparison_blocks_over_phases": complete,
        "edit_distance_lower_bound": max(0, complete - templates),
    }


def annular_hierarchy_certificate(bits: str, k: int, templates: int, budget: int) -> dict:
    """Disprove E<=budget by distinctness at the possible displaced starts."""
    n = len(bits)
    powers = [1]
    while powers[-1] * k <= n:
        powers.append(powers[-1] * k)
    rows = []
    total = 0
    for level in range(len(powers) - 1):
        left, right = powers[level], powers[level + 1]
        for width in powers[:level + 1]:
            last_start = min(n - width, right + budget)
            if last_start < 0 or not all_factors_distinct(bits, width, last_start):
                continue
            complete = (right - left) // width - 1
            forced = max(0, complete - templates)
            if forced:
                rows.append({
                    "annulus": [left, right],
                    "scale": width,
                    "last_checked_target_start": last_start,
                    "minimum_complete_blocks": complete,
                    "forced_edits": forced,
                })
                total += forced
            break
    return {
        "prefix_length": n,
        "hierarchy_scale_base": k,
        "templates": templates,
        "assumed_edit_budget": budget,
        "forced_edits_under_assumed_budget": total,
        "contradiction": total > budget,
        "certified_lower_bound": budget + 1 if total > budget else None,
        "annuli": rows,
    }


def block_endpoint_certificate(bits: str, width: int = 32) -> dict:
    """Exact endpoint denominator and least denominator inside one cylinder."""
    assert 1 <= width <= len(bits)
    value = int(bits[:width], 2)
    modulus = 1 << width
    common = gcd(value, modulus)
    # For each denominator q, ceil(value*q/modulus) is the first numerator
    # that can meet the closed lower endpoint. Test the open upper endpoint.
    for denominator in range(1, modulus + 1):
        numerator = (value * denominator + modulus - 1) // modulus
        if numerator * modulus < (value + 1) * denominator:
            assert value * denominator <= numerator * modulus
            return {
                "base": 2,
                "offset": 0,
                "width": width,
                "block": bits[:width],
                "block_integer": value,
                "modulus": modulus,
                "gcd": common,
                "additive_order": modulus // common,
                "exact_endpoint_numerator": value // common,
                "minimum_cylinder_denominator": denominator,
                "matching_numerator": numerator,
                "smaller_denominators_exhaustively_rejected": denominator - 1,
            }
    raise AssertionError("The exact radix endpoint always supplies a match")


def main() -> None:
    if not __debug__:
        raise RuntimeError("Do not run with -O")
    parser = argparse.ArgumentParser()
    parser.add_argument("--bits", type=int, default=65536)
    parser.add_argument("--output", type=Path, default=Path(__file__).resolve().parents[1] / "checks")
    parser.add_argument("--compare-prefix", type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    bits, enclosure = certify_pi(args.bits)
    if args.compare_prefix:
        supplied = args.compare_prefix.read_text().strip()
        assert supplied[:len(bits)] == bits
        enclosure["supplied_prefix_recomputed_and_matched"] = True
    (args.output / "pi_binary.txt").write_text(bits + "\n")
    (args.output / "pi_interval.json").write_text(json.dumps(enclosure, indent=2) + "\n")
    linear = [linear_complexity_certificate(bits, slope) for slope in (1, 2, 3, 4, 8, 16, 32)]
    (args.output / "linear_complexity_edit_certificates.json").write_text(json.dumps(linear, separators=(",", ":")) + "\n")
    hierarchy = [single_scale_hierarchy_certificate(bits, 32, templates) for templates in (1, 2, 4, 16, 64)]
    annular = annular_hierarchy_certificate(bits, 2, 2, 2016) if len(bits) == 65536 else None
    if annular:
        assert annular["contradiction"]
    receipt = {
        "scope": "Exact finite edit lower bounds; independent of CPST and of asymptotic normality claims.",
        "digit_certificate": {k: v for k, v in enclosure.items() if "numerator" not in k},
        "linear_complexity_bounds": [{k: v for k, v in row.items() if k != "pieces"} for row in linear],
        "single_scale_hierarchy_bounds": hierarchy,
        "annular_hierarchy_certificate": annular,
        "block_endpoint_example": block_endpoint_certificate(bits),
    }
    (args.output / "edit_certificate_summary.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print(json.dumps(receipt, indent=2))


if __name__ == "__main__":
    main()

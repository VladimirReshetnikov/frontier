#!/usr/bin/env python3
"""Certify a finite prefix of pi with BBP, then count its finite word statistics.

Only Python's standard library is used. Every digit is certified by an integer
interval; no floating-point digits, probabilistic hashes, or remote data enter.
The output is a finite computation and does not verify any asymptotic theorem.
"""
from __future__ import annotations

import argparse
from fractions import Fraction
from pathlib import Path
import hashlib
import json

if not __debug__:
    raise RuntimeError("Run without -O: exact certificate assertions must remain enabled")


def bbp_coefficient(k: int) -> Fraction:
    return (Fraction(4, 8*k+1) - Fraction(2, 8*k+4)
            - Fraction(1, 8*k+5) - Fraction(1, 8*k+6))


def certified_hex_digits(count: int, guard: int = 12) -> tuple[str, dict]:
    """Return count hex fractional digits, with a rigorous interval receipt.

    Set n=count+guard. Round each of the n+1 terms of 16^n times
    the BBP partial sum down to an integer. The aggregate rounding loss
    is less than n+1. The positive omitted scaled tail is at most
    1/((8n+9)(8n+10)) < 1. Thus L < 16^n*pi < L+n+2.
    Equal quotients of these endpoints by 16^guard certify the prefix.
    """
    assert count > 0 and guard > 0
    n = count + guard
    low = 0
    for k in range(n + 1):
        r = bbp_coefficient(k)
        assert r > 0
        low += (r.numerator << (4*(n-k))) // r.denominator
    high = low + n + 2
    shift = 4*guard
    floor_low, floor_high = low >> shift, high >> shift
    if floor_low != floor_high:
        raise ArithmeticError("Ambiguous last digit: increase --guard")
    encoded = format(floor_low, "X")
    assert encoded[0] == "3" and len(encoded) == count + 1
    digits = encoded[1:]
    receipt = {
        "method": "termwise integer BBP interval",
        "hex_fractional_digits": count,
        "guard_hex_digits": guard,
        "last_summand_index": n,
        "scaled_interval_width": n + 2,
        "scaled_tail_upper_bound": f"1/{(8*n+9)*(8*n+10)}",
        "endpoint_quotients_equal": True,
        "fractional_hex_sha256": hashlib.sha256(digits.encode()).hexdigest(),
        "first_64_hex_digits": digits[:64],
        "last_64_hex_digits": digits[-64:],
    }
    return digits, receipt


def suffix_array(text: str) -> list[int]:
    """Exact doubling algorithm; all sort keys are integer pairs."""
    n = len(text)
    order = list(range(n))
    rank = [ord(c) for c in text]
    width = 1
    while width < n:
        def key(i: int) -> tuple[int, int]:
            return rank[i], rank[i+width] if i+width < n else -1
        order.sort(key=key)
        fresh = [0] * n
        for a, b in zip(order, order[1:]):
            fresh[b] = fresh[a] + (key(a) != key(b))
        rank = fresh
        if rank[order[-1]] == n-1:
            break
        width *= 2
    return order


def longest_repeat(text: str) -> tuple[int, list[int]]:
    """Maximum exact repeated substring length, allowing overlap.

    A longest common prefix occurs among two adjacent sorted suffixes.
    Kasai's algorithm computes all of these lengths exactly.
    """
    n = len(text)
    if n < 2:
        return 0, []
    sa = suffix_array(text)
    inverse = [0] * n
    for rank, start in enumerate(sa):
        inverse[start] = rank
    length = best = 0
    witness: list[int] = []
    for start in range(n):
        rank = inverse[start]
        if rank == n-1:
            length = 0
            continue
        other = sa[rank+1]
        while start+length < n and other+length < n and text[start+length] == text[other+length]:
            length += 1
        if length > best:
            best, witness = length, sorted([start, other])
        length = max(0, length-1)
    if witness:
        a, b = witness
        assert text[a:a+best] == text[b:b+best]
    return best, witness


def word_counts(text: str, width: int) -> dict[str, int]:
    counts: dict[str, int] = {}
    for i in range(len(text)-width+1):
        word = text[i:i+width]
        counts[word] = counts.get(word, 0) + 1
    return counts


def brute_longest_repeat(text: str) -> int:
    best = 0
    for i in range(len(text)):
        for j in range(i+1, len(text)):
            length = 0
            while j+length < len(text) and text[i+length] == text[j+length]:
                length += 1
            best = max(best, length)
    return best


def self_check() -> int:
    checked = 0
    for n in range(1, 10):
        for value in range(1 << n):
            text = format(value, f"0{n}b")
            assert longest_repeat(text)[0] == brute_longest_repeat(text)
            checked += 1
    return checked


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--hex-digits", type=int, default=8192)
    parser.add_argument("--guard", type=int, default=12)
    parser.add_argument("--output", type=Path,
                        default=Path(__file__).resolve().parents[1]/"checks")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    checks = self_check()
    hex_digits, certificate = certified_hex_digits(args.hex_digits, args.guard)
    bits = "".join(format(int(c, 16), "04b") for c in hex_digits)
    stats = []
    for n in sorted(set([x for x in (512, 2048, 8192, 32768) if x <= len(bits)] + [len(bits)])):
        sample = bits[:n]
        repeat, starts = longest_repeat(sample)
        row = {
            "binary_digits": n,
            "ones": sample.count("1"),
            "digit_changes": sum(a != b for a,b in zip(sample,sample[1:])),
            "longest_repeated_substring": repeat,
            "witness_starts_zero_based": starts,
            "universal_predictor_state_lower_bounds": {
                str(errors): max(1, n-(errors+1)*(repeat+1)+1)
                for errors in (0,1,10,100)
            },
        }
        stats.append(row)
    final_counts = []
    for width in (1,2,4,8,10,12,16):
        if width > len(bits):
            continue
        counts = word_counts(bits, width)
        full = len(counts) == (1 << width)
        final_counts.append({
            "width": width,
            "observed_words": len(counts),
            "possible_words": 1 << width,
            "starts": len(bits)-width+1,
            "min_count_including_unseen": min(counts.values()) if full else 0,
            "max_count": max(counts.values()),
        })
    result = {
        "scope": "Certified finite prefix only; no asymptotic inference.",
        "exact_suffix_array_self_checks": checks,
        "certificate": certificate,
        "binary_prefix_statistics": stats,
        "full_prefix_word_counts": final_counts,
    }
    path = args.output / "certified_digit_statistics.json"
    path.write_text(json.dumps(result, indent=2)+"\n")
    (args.output/"certified_pi_hex.txt").write_text(
        "3.\n" + "\n".join(hex_digits[i:i+64] for i in range(0,len(hex_digits),64))+"\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()

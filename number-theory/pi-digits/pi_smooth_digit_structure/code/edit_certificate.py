"""Exact finite edit-distance certificates against p_v(k) <= C*k.

This reads an already certified digit string; it does not certify the
constant from which that string was obtained.  No floating-point arithmetic
is used.  Every returned cell is checked by direct factor enumeration.
"""

from __future__ import annotations

import argparse
from fractions import Fraction
import itertools
import json
from math import isqrt
from pathlib import Path


def longest_repeats_by_prefix(word: str) -> list[int]:
    """Return ell[t] for each prefix word[:t], allowing overlaps.

    In the online suffix automaton, the suffix link of the new final state
    represents the longest suffix that already had an earlier occurrence.
    Taking the running maximum therefore gives the longest repetition in
    each complete prefix.
    """
    transitions: list[dict[str, int]] = [{}]
    links = [-1]
    lengths = [0]
    last = 0
    ell = [0]
    for symbol in word:
        current = len(transitions)
        transitions.append({})
        links.append(0)
        lengths.append(lengths[last] + 1)
        p = last
        while p >= 0 and symbol not in transitions[p]:
            transitions[p][symbol] = current
            p = links[p]
        if p < 0:
            links[current] = 0
        else:
            q = transitions[p][symbol]
            if lengths[p] + 1 == lengths[q]:
                links[current] = q
            else:
                clone = len(transitions)
                transitions.append(transitions[q].copy())
                lengths.append(lengths[p] + 1)
                links.append(links[q])
                while p >= 0 and transitions[p].get(symbol) == q:
                    transitions[p][symbol] = clone
                    p = links[p]
                links[q] = links[current] = clone
        last = current
        ell.append(max(ell[-1], lengths[links[current]]))
    return ell


def brute_longest_repeat(word: str) -> int:
    for length in range(len(word) - 1, 0, -1):
        factors = [word[i : i + length]
                   for i in range(len(word) - length + 1)]
        if len(set(factors)) < len(factors):
            return length
    return 0


def certify_cells(word: str, C: Fraction, start: int = 0,
                  k0: int = 1) -> list[dict[str, int]]:
    if C < 1 or not 0 <= start <= len(word) or k0 < 1:
        raise ValueError("Require C>=1, valid start and k0>=1")
    ell = longest_repeats_by_prefix(word)
    cells = []
    a = start
    for t in range(a + 1, len(word) + 1):
        k = max(k0, ell[t] + 1)
        if t - a - k + 1 <= C * k:
            continue
        factors = [word[j : j + k] for j in range(a, t - k + 1)]
        assert len(set(factors)) == len(factors)
        assert len(factors) > C * k
        cells.append({"start": a, "end": t, "length": t - a,
                      "factor_length": k, "distinct_factors": len(factors)})
        a = t
    return cells


def edit_distance(a: str, b: str) -> int:
    old = list(range(len(b) + 1))
    for i, x in enumerate(a, 1):
        new = [i]
        for j, y in enumerate(b, 1):
            new.append(min(old[j] + 1, new[-1] + 1,
                           old[j - 1] + (x != y)))
        old = new
    return old[-1]


def linear_complexity(word: str, C: Fraction, k0: int = 1) -> bool:
    return all(len({word[i : i + k]
                    for i in range(len(word) - k + 1)}) <= C * k
               for k in range(k0, len(word) + 1))


def finite_checks() -> dict[str, int]:
    words = ["".join(bits) for n in range(9)
             for bits in itertools.product("01", repeat=n)]
    repeat_checks = 0
    for word in words:
        actual = longest_repeats_by_prefix(word)
        for t, value in enumerate(actual):
            assert value == brute_longest_repeat(word[:t])
            repeat_checks += 1
    target_words = words[:127]  # all binary words of lengths at most 6
    edit_checks = 0
    for C in (Fraction(1), Fraction(3, 2), Fraction(2)):
        targets = [v for v in target_words if linear_complexity(v, C)]
        for word in words:
            for start in (0, len(word) // 2):
                cells = certify_cells(word, C, start)
                if not cells:
                    continue
                for target in targets:
                    assert edit_distance(word[start:], target) >= len(cells)
                    edit_checks += 1
    return {"prefix_repetition_checks": repeat_checks,
            "edit_alignment_checks": edit_checks}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("digits", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    word = "".join(args.digits.read_text().split())
    result = {"input": str(args.digits), "digits": len(word),
              "finite_checks": finite_checks(), "certificates": []}
    for start in (0, isqrt(len(word))):
        for C in (Fraction(1), Fraction(2), Fraction(3), Fraction(10)):
            cells = certify_cells(word, C, start)
            result["certificates"].append(
                {"complexity_coefficient": str(C), "source_start": start,
                 "source_end": len(word), "minimum_edits": len(cells),
                 "cells": cells})
    payload = json.dumps(result, indent=2)
    if args.output:
        args.output.write_text(payload + "\n")
    print(json.dumps({**{k: v for k, v in result.items() if k != "certificates"},
                      "certificates": [
                          {k: v for k, v in row.items() if k != "cells"}
                          for row in result["certificates"]]}, indent=2))


if __name__ == "__main__":
    main()

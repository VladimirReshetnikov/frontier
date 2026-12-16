#!/usr/bin/env python3
"""Exact digit certificates and finite word statistics for pi and pi squared.

Run with Python 3.10 or later, without -O. Only the standard library is used.
The first 65,536 fractional binary digits of both constants are certified by
integer interval arithmetic applied to Machin's identity. No floating-point
value of pi is used. Hexadecimal digits are grouped from those same bits.

The suffix-array implementation is checked against exhaustive naive searches
on small words before it is used for the tables. All overlaps are allowed.
These computations are finite illustrations. They do not prove normality,
the coefficient-field Subspace Theorem, or any asymptotic statement.
"""

from __future__ import annotations

import hashlib
import itertools
import json
from fractions import Fraction
from pathlib import Path
from time import perf_counter


ROOT = Path(__file__).resolve().parent
DIGIT_BITS = 65_536
BINARY_SIZES = (1_024, 4_096, 16_384, 65_536)
HEX_SIZES = (256, 1_024, 4_096, 16_384)


def atan_reciprocal_interval(m: int, precision: int) -> tuple[int, int, int]:
    """Return integers lo,hi with lo/2**precision <= atan(1/m) <= hi/2**precision.

    The alternating-series terms are enclosed individually using exact floors.
    q=floor(2**precision/m**(2*k+1)) is updated by exact integer division.
    floor(q/(2*k+1)) equals floor of the exact scaled k-th term. At the
    first zero term floor, the entire remaining alternating tail has absolute
    value less than one unit of the fixed-point scale and known sign.
    """
    assert m >= 2 and precision > 0
    scale = 1 << precision
    q = scale // m
    lo = hi = 0
    k = 0
    while True:
        term = q // (2 * k + 1)
        if term == 0:
            if k % 2:
                lo -= 1
            else:
                hi += 1
            return lo, hi, k
        if k % 2:
            lo -= term + 1
            hi -= term
        else:
            lo += term
            hi += term + 1
        q //= m * m
        k += 1


def complex_fraction_multiply(z, w):
    return (z[0] * w[0] - z[1] * w[1],
            z[0] * w[1] + z[1] * w[0])


def check_machin_identity() -> None:
    """Check the rational tangent identity behind 4 atan(1/5)-atan(1/239)=pi/4.

    Its angle is positive and below pi/2: atan(1/5)>1/5-1/(3*5**3),
    atan(1/239)<1/239, and 4 atan(1/5)<4/5<pi/2 (pi>2).
    The displayed exact identity then fixes the branch.
    """
    z = (Fraction(1), Fraction(0))
    for _ in range(4):
        z = complex_fraction_multiply(z, (Fraction(1), Fraction(1, 5)))
    z = complex_fraction_multiply(z, (Fraction(1), Fraction(-1, 239)))
    assert z[0] == z[1] > 0
    assert 4 * (Fraction(1, 5) - Fraction(1, 3 * 5**3)) - Fraction(1, 239) > 0


def certified_digits(bits: int):
    guard = 64
    while True:
        precision = bits + guard
        a_lo, a_hi, a_terms = atan_reciprocal_interval(5, precision)
        c_lo, c_hi, c_terms = atan_reciprocal_interval(239, precision)
        pi_lo = 16 * a_lo - 4 * c_hi
        pi_hi = 16 * a_hi - 4 * c_lo
        assert 0 < pi_lo < pi_hi
        p0, p1 = pi_lo >> guard, pi_hi >> guard
        # Squaring preserves the endpoint order because both endpoints are positive.
        square_shift = 2 * precision - bits
        s0, s1 = pi_lo * pi_lo >> square_shift, pi_hi * pi_hi >> square_shift
        if p0 == p1 and s0 == s1:
            break
        guard += 32
    mask = (1 << bits) - 1
    pi_bits = format(p0 & mask, f"0{bits}b")
    pi_squared_bits = format(s0 & mask, f"0{bits}b")
    assert len(pi_bits) == len(pi_squared_bits) == bits
    certificate = {
        "fractional_bits": bits,
        "guard_bits": guard,
        "denominator_power_of_two": precision,
        "pi_lower_numerator_hex": format(pi_lo, "x"),
        "pi_upper_numerator_hex": format(pi_hi, "x"),
        "atan_1_5_terms": a_terms,
        "atan_1_239_terms": c_terms,
        "pi_integer_part": p0 >> bits,
        "pi_squared_integer_part": s0 >> bits,
        "certification": (
            "Both endpoints have the same integer floor after multiplication by 2^fractional_bits; "
            "the positive pi interval is squared exactly to certify pi^2."
        ),
    }
    assert certificate["pi_integer_part"] == 3
    assert certificate["pi_squared_integer_part"] == 9
    return pi_bits, pi_squared_bits, pi_lo, pi_hi, precision, certificate


def suffix_array(text: list[int]) -> list[int]:
    """Prefix-doubling suffix array, with an implicit end sentinel of rank -1."""
    n = len(text)
    if n == 0:
        return []
    sa = list(range(n))
    ranks = text[:]
    step = 1
    while True:
        sa.sort(key=lambda i: (ranks[i], ranks[i + step] if i + step < n else -1))
        new_ranks = [0] * n
        classes = 0
        previous_key = None
        for i in sa:
            key = ranks[i], ranks[i + step] if i + step < n else -1
            if previous_key is not None and key != previous_key:
                classes += 1
            new_ranks[i] = classes
            previous_key = key
        ranks = new_ranks
        if classes == n - 1:
            return sa
        step *= 2


def adjacent_lcp(text: list[int], sa: list[int]) -> list[int]:
    """Kasai's exact O(n) LCP algorithm: result[r]=lcp(sa[r-1],sa[r])."""
    n = len(text)
    rank = [0] * n
    for r, start in enumerate(sa):
        rank[start] = r
    lcp = [0] * n
    h = 0
    for i in range(n):
        r = rank[i]
        if r == 0:
            h = 0
            continue
        j = sa[r - 1]
        while i + h < n and j + h < n and text[i + h] == text[j + h]:
            h += 1
        lcp[r] = h
        if h:
            h -= 1
    return lcp


def word_statistics(first: str, second: str):
    """Compute the repeated maximum in first and the common maximum across both.

    The combined suffix array uses one unique separator, strictly below all
    digit symbols. For repeated words, consecutive suffixes from the first
    source suffice; their LCP is the minimum adjacent LCP across the interval
    between them. For common words, an adjacent pair of different source
    colors realizes a maximum. The separator prevents crossing a boundary.
    """
    n = len(first)
    text = [ord(c) + 1 for c in first] + [0] + [ord(c) + 1 for c in second]
    sa = suffix_array(text)
    lcp = adjacent_lcp(text, sa)

    def color(index):
        return 0 if index < n else (-1 if index == n else 1)

    repeated = {"length": 0, "start_1": 0, "start_2": 0, "word": ""}
    common = {"length": 0, "start_pi": 0, "start_pi_squared": 0, "word": ""}
    previous_first = None
    running_minimum = len(text) + 1
    for r, start in enumerate(sa):
        if previous_first is not None:
            running_minimum = min(running_minimum, lcp[r])
        if color(start) == 0:
            if previous_first is not None and running_minimum > repeated["length"]:
                a, b = sorted((previous_first, start))
                length = running_minimum
                repeated = {"length": length, "start_1": a, "start_2": b,
                            "word": first[a:a + length]}
            previous_first = start
            running_minimum = len(text) + 1
        if r and color(start) >= 0 and color(sa[r - 1]) >= 0 and color(start) != color(sa[r - 1]):
            if lcp[r] > common["length"]:
                a, b = (start, sa[r - 1]) if color(start) == 0 else (sa[r - 1], start)
                b -= n + 1
                length = lcp[r]
                common = {"length": length, "start_pi": a, "start_pi_squared": b,
                          "word": first[a:a + length]}
    return repeated, common


def naive_lcp(a: str, i: int, b: str, j: int) -> int:
    n = 0
    while i + n < len(a) and j + n < len(b) and a[i + n] == b[j + n]:
        n += 1
    return n


def check_witnesses(a, b, repeated, common):
    n = repeated["length"]
    if n:
        i, j = repeated["start_1"], repeated["start_2"]
        assert 0 <= i < j and i + n <= len(a) and j + n <= len(a)
        assert a[i:i + n] == a[j:j + n] == repeated["word"]
    n = common["length"]
    if n:
        i, j = common["start_pi"], common["start_pi_squared"]
        assert 0 <= i and 0 <= j and i + n <= len(a) and j + n <= len(b)
        assert a[i:i + n] == b[j:j + n] == common["word"]


def check_suffix_algorithm() -> int:
    count = 0
    for alphabet, max_length in (("01", 5), ("012", 3)):
        words = ["".join(w) for n in range(max_length + 1)
                 for w in itertools.product(alphabet, repeat=n)]
        for a in words:
            naive_repeated = max((naive_lcp(a, i, a, j)
                                  for i in range(len(a)) for j in range(i + 1, len(a))), default=0)
            for b in words:
                repeated, common = word_statistics(a, b)
                naive_common = max((naive_lcp(a, i, b, j)
                                    for i in range(len(a)) for j in range(len(b))), default=0)
                assert repeated["length"] == naive_repeated
                assert common["length"] == naive_common
                check_witnesses(a, b, repeated, common)
                count += 1
    # One long overlap is an explicit guard against accidentally requiring disjoint words.
    assert word_statistics("0" * 100, "1")[0]["length"] == 99
    return count


def polynomial_product(a, b):
    answer = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            answer[i + j] += x * y
    return answer


def check_bbp(pi_lo: int, pi_hi: int, precision: int):
    denominators = ([1, 8], [4, 8], [5, 8], [6, 8])
    numerator = [0] * 4
    for i, coefficient in enumerate((4, -2, -1, -1)):
        product = [1]
        for j, denominator in enumerate(denominators):
            if i != j:
                product = polynomial_product(product, denominator)
        for k, value in enumerate(product):
            numerator[k] += coefficient * value
    assert numerator == [376, 1208, 960, 0]
    reduced_denominator = [1]
    for factor in ([1, 8], [1, 2], [5, 8], [3, 4]):
        reduced_denominator = polynomial_product(reduced_denominator, factor)
    assert reduced_denominator == [15, 194, 712, 1024, 512]
    # Exact coefficient identity 15 D(k)-64 k^2 N(k)>0 for every k>=0.
    bound_polynomial = [15 * d for d in reduced_denominator]
    for j, coefficient in enumerate((47, 151, 120)):
        bound_polynomial[j + 2] -= 64 * coefficient
    assert bound_polynomial == [225, 2910, 7672, 5696, 0]
    assert all(c > 0 for c in bound_polynomial[:-1])
    # The optimal first-order shift a=89/240 gives the lower comparison
    # R(k)>15/(64(k+a)^2). Jensen with P(J=j)=15*16^(-j) and E[J]=16/15
    # gives the tail lower bound 1/(64(n+23/16)^2)=4/(16n+23)^2.
    shift = Fraction(89, 240)
    shifted_product = polynomial_product([shift * shift, 2 * shift, 1], [47, 151, 120])
    lower_polynomial = [900 * (64 * x - 15 * y)
                        for x, y in zip(shifted_product, reduced_denominator)]
    assert lower_polynomial == [169787, 584911, 496440, 0, 0]
    scale = 1 << precision
    partial = Fraction(0)
    for n in range(129):
        r = Fraction(4, 8 * n + 1) - Fraction(2, 8 * n + 4) - Fraction(1, 8 * n + 5) - Fraction(1, 8 * n + 6)
        simplified = Fraction(120 * n * n + 151 * n + 47,
                              (8 * n + 1) * (2 * n + 1) * (8 * n + 5) * (4 * n + 3))
        assert r == simplified > 0
        partial = 16 * partial + r
        tail_lo = Fraction(16**n * pi_lo, scale) - partial
        tail_hi = Fraction(16**n * pi_hi, scale) - partial
        assert Fraction(4, (16 * n + 23)**2) < tail_lo <= tail_hi < Fraction(1, 64 * (n + 1)**2)
    return {
        "reduced_numerator_ascending": [47, 151, 120],
        "reduced_denominator_ascending": reduced_denominator,
        "positive_bound_polynomial_ascending": bound_polynomial[:-1],
        "shifted_lower_comparison_polynomial_ascending": [169787, 584911, 496440],
        "certified_tail_checks": 129,
        "tail_indices": [0, 128],
        "tail_bound": "4/(16n+23)^2 < 16^n*pi - sum_{k=0}^n 16^(n-k)R(k) < 1/(64(n+1)^2)",
    }


def write_latex_table(rows):
    row_end = chr(92) * 2
    lines = [
        "% Generated by verify.py; exact finite data, not asymptotic evidence.",
        "\\begin{tabular}{llrr}",
        "\\toprule",
        "Base & Prefix length $N$ & $L_{\\pi}(N)$ & $L_{\\pi,\\pi^2}(N)$ " + row_end,
        "\\midrule",
    ]
    for row in rows:
        n = f"{row['prefix_length']:,}".replace(",", "\\,")
        lines.append(f"{row['base']} & ${n}$ & {row['longest_repeated_pi']['length']} & {row['longest_common_pi_pi_squared']['length']} " + row_end)
    lines += ["\\bottomrule", "\\end{tabular}", ""]
    (ROOT / "stats_table.tex").write_text("\n".join(lines), encoding="utf-8")


def main():
    if not __debug__:
        raise RuntimeError("Run without -O, because exact validation uses assertions.")
    started = perf_counter()
    ROOT.mkdir(parents=True, exist_ok=True)
    (ROOT / "digits").mkdir(exist_ok=True)
    check_machin_identity()
    t = perf_counter()
    pi_bits, pi_squared_bits, pi_lo, pi_hi, precision, certificate = certified_digits(DIGIT_BITS)
    digit_time = perf_counter() - t
    print(f"Certified {DIGIT_BITS:,} fractional binary digits of pi and pi^2 in {digit_time:.3f} seconds.", flush=True)
    pi_hex = format(int(pi_bits, 2), f"0{DIGIT_BITS // 4}x")
    pi_squared_hex = format(int(pi_squared_bits, 2), f"0{DIGIT_BITS // 4}x")
    files = {
        "pi_binary.txt": pi_bits,
        "pi_squared_binary.txt": pi_squared_bits,
        "pi_hex.txt": pi_hex,
        "pi_squared_hex.txt": pi_squared_hex,
    }
    certificate["digit_files"] = {}
    for filename, digits in files.items():
        payload = (digits + "\n").encode("ascii")
        (ROOT / "digits" / filename).write_bytes(payload)
        certificate["digit_files"][filename] = {
            "digits": len(digits), "sha256": hashlib.sha256(payload).hexdigest()
        }
    (ROOT / "digit_certificate.json").write_text(json.dumps(certificate, indent=2) + "\n", encoding="utf-8")
    t = perf_counter()
    algorithm_cases = check_suffix_algorithm()
    algorithm_time = perf_counter() - t
    print(f"Suffix/LCP algorithm agrees with naive searches on {algorithm_cases:,} exhaustive word pairs ({algorithm_time:.3f} seconds).", flush=True)
    t = perf_counter()
    bbp = check_bbp(pi_lo, pi_hi, precision)
    bbp_time = perf_counter() - t
    print(f"Exact BBP polynomial identities and 129 certified positive-tail checks passed ({bbp_time:.3f} seconds).", flush=True)
    rows = []
    t = perf_counter()
    for base, first, second, sizes in ((2, pi_bits, pi_squared_bits, BINARY_SIZES),
                                       (16, pi_hex, pi_squared_hex, HEX_SIZES)):
        for n in sizes:
            a, b = first[:n], second[:n]
            repeated, common = word_statistics(a, b)
            check_witnesses(a, b, repeated, common)
            row = {"base": base, "prefix_length": n, "longest_repeated_pi": repeated,
                   "longest_common_pi_pi_squared": common}
            rows.append(row)
            print(f"base {base:2d}, N={n:6d}: repeated pi={repeated['length']:2d}, common pi/pi^2={common['length']:2d}", flush=True)
    statistics_time = perf_counter() - t
    results = {
        "scope": "Exact finite illustrations; no claim of a proof of normality or of an asymptotic theorem.",
        "definitions": {
            "longest_repeated_pi": "Maximum length of identical substrings at distinct starts in the first N digits of pi, with both occurrences entirely contained in the prefix; overlaps allowed.",
            "longest_common_pi_pi_squared": "Maximum length of a common substring of the first N digits of pi and the first N digits of pi^2, with both occurrences entirely contained.",
            "indices": "Zero-based fractional digit positions. One witnessing pair is recorded for each maximum."
        },
        "fractional_binary_digits_certified": DIGIT_BITS,
        "exhaustive_suffix_algorithm_test_pairs": algorithm_cases,
        "bbp_checks": bbp,
        "rows": rows,
        "timing_seconds": {
            "digit_certification": digit_time,
            "suffix_algorithm_validation": algorithm_time,
            "bbp_checks": bbp_time,
            "word_statistics": statistics_time,
            "total": perf_counter() - started,
        },
    }
    (ROOT / "results.json").write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    write_latex_table(rows)
    print(f"All checks passed. Total runtime: {perf_counter() - started:.3f} seconds.", flush=True)


if __name__ == "__main__":
    main()

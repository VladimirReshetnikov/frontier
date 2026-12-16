#!/usr/bin/env python3
"""Certify a finite paired-block bijection from the binary digits of pi.

Uses only the Python standard library and exact integer/Fraction arithmetic.
This checks a finite example, not the asymptotic theorem in the paper.
Run this script directly to regenerate pi_block_example.json and
example_table.tex beside the script. Binary fractional digits are indexed
from zero: start 0 is the first digit after pi's binary radix point.
"""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path


BITS = 4096
R = 8
FIRST_START = 64
GUARD_HEX_DIGITS = 8


def bbp_coefficient(n):
    return (Fraction(4, 8*n+1) - Fraction(2, 8*n+4)
            - Fraction(1, 8*n+5) - Fraction(1, 8*n+6))


def floor_fraction(x):
    return x.numerator // x.denominator


def fraction_sha256(x):
    """Hash a canonical exact representation without large decimal strings."""
    canonical = f"{x.numerator:x}/{x.denominator:x}".encode("ascii")
    return sha256(canonical).hexdigest()


def certify_binary_digits():
    m = (BITS+3)//4 + GUARD_HEX_DIGITS
    partial = sum((bbp_coefficient(n) / (16**n)
                   for n in range(m+1)), Fraction(0))
    # For n>=1, |R(n)| <= 23/(64*n*n). Thus the omitted tail
    # after term m is at most 23/(960*(m+1)^2*16^m).
    tail = Fraction(23, 960*(m+1)**2*16**m)
    lo, hi = partial-tail, partial+tail
    integer_part = floor_fraction(lo)
    if floor_fraction(hi) != integer_part:
        raise ArithmeticError("Integer part is not certified")
    scale = 1 << BITS
    lower_floor = floor_fraction((lo-integer_part)*scale)
    upper_floor = floor_fraction((hi-integer_part)*scale)
    if lower_floor != upper_floor:
        raise ArithmeticError("The BBP interval crosses a binary cylinder boundary")
    digits = f"{lower_floor:0{BITS}b}"
    if len(digits) != BITS:
        raise ArithmeticError("Unexpected fractional-digit length")
    metadata = {
        "method": "Exact BBP partial sum with symmetric rational tail enclosure",
        "fractional_binary_digits_certified": BITS,
        "integer_part": integer_part,
        "largest_included_bbp_index": m,
        "included_bbp_terms": m+1,
        "guard_hex_digits": GUARD_HEX_DIGITS,
        "tail_bound": f"23 / (960 * {m+1}^2 * 16^{m})",
        "lower_upper_scaled_fractional_floors_equal": True,
        "floor_scale": f"2^{BITS}",
        "binary_digits_ascii_sha256": sha256(digits.encode("ascii")).hexdigest(),
        "scaled_floor_big_endian_sha256": sha256(
            lower_floor.to_bytes((BITS+7)//8, "big")).hexdigest(),
        "partial_sum_canonical_hex_fraction_sha256": fraction_sha256(partial),
        "lower_endpoint_canonical_hex_fraction_sha256": fraction_sha256(lo),
        "upper_endpoint_canonical_hex_fraction_sha256": fraction_sha256(hi),
        "canonical_fraction_hash_encoding": "lowercase signed numerator hex, slash, denominator hex; ASCII",
        "first_64_binary_fractional_digits": digits[:64],
    }
    return digits, metadata


def reduced(x, basis):
    for pivot in sorted(basis, reverse=True):
        if (x >> pivot) & 1:
            x ^= basis[pivot]
    return x


def construct_pairs(words):
    """Use earliest permitted endpoints, removing all overlapping windows."""
    available = set(words)
    basis = {}
    pairs = []
    for _ in range(R):
        if not available:
            raise ArithmeticError("No first endpoint remains")
        u = min(available)
        available.difference_update(range(u-R+1, u+R))
        found = None
        for v in sorted(available):
            pivot_value = reduced(words[u] ^ words[v], basis)
            if pivot_value:
                found = (v, pivot_value)
                break
        if found is None:
            raise ArithmeticError("No independent pair difference remains")
        v, pivot_value = found
        basis[pivot_value.bit_length()-1] = pivot_value
        pairs.append((u, v))
        available.difference_update(range(v-R+1, v+R))
    return pairs


def verify_certificate(words, pairs):
    endpoints = [j for pair in pairs for j in pair]
    if len(endpoints) != 2*R or len(set(endpoints)) != 2*R:
        raise ArithmeticError("Endpoint distinctness failed")
    if any(abs(i-j) < R for i, j in combinations(endpoints, 2)):
        raise ArithmeticError("Selected digit blocks overlap")
    basis = {}
    for u, v in pairs:
        x = reduced(words[u] ^ words[v], basis)
        if not x:
            raise ArithmeticError("The pair differences are dependent")
        basis[x.bit_length()-1] = x
    values = []
    for seed in range(1 << R):
        value = 0
        for i, pair in enumerate(pairs):
            value ^= words[pair[(seed >> i) & 1]]
        values.append(value)
    if sorted(values) != list(range(1 << R)):
        raise ArithmeticError("Transversal XOR outputs are not a bijection")
    return values


def latex_table(rows, metadata, defect, count):
    lines = [
        "% Generated by check_pi_blocks.py; zero-based fractional digit starts.",
        r"\begin{table}[htbp]",
        r"\centering",
        r"\small",
        r"\begin{tabular}{r r c r c c}",
        r"\toprule",
        r"Pair & Start $u_i$ & Block $W_{u_i}$ & Start $v_i$ & Block $W_{v_i}$ & XOR difference \\",
        r"\midrule",
    ]
    for row in rows:
        lines.append(
            f"{row['pair']} & {row['u_start']} & \\texttt{{{row['u_bits']}}} & "
            f"{row['v_start']} & \\texttt{{{row['v_bits']}}} & "
            f"\\texttt{{{row['xor_difference_bits']}}} " + chr(92)*2)
    lines += [
        r"\bottomrule",
        r"\end{tabular}",
        r"\caption{Eight independent pair differences from sixteen disjoint binary blocks of $\pi$. Starts are indexed from zero in the fractional digit string: start $0$ denotes the first digit after the radix point.}",
        r"\label{tab:pi-pair-example}",
        r"\end{table}",
        "",
        "The companion script certifies the first $4096$ binary fractional digits "
        "by evaluating the BBP sum through index $M=1032$ with exact rational "
        "arithmetic and enclosing its omitted tail by "
        r"$23/(960\cdot 1033^2\cdot16^{1032})$. "
        "The two enclosing endpoints, after subtracting the integer part and "
        "multiplying by $2^{4096}$, have the same floor. "
        f"Among the ${count}$ length-eight windows at starts $64$ through $4088$, "
        f"the minimum number outside any affine hyperplane is ${defect}$. "
        "The eight displayed differences have rank eight over $\\mathbb F_2$. "
        "Choosing one block from each pair and taking their XOR gives each of "
        "the $256$ eight-bit words exactly once among the $256$ choices. "
        "This is a certified finite example; it does not verify the asymptotic theorem.",
        "",
        "% SHA-256 of the 4096 ASCII binary digits, with no trailing newline:",
        "% " + metadata["binary_digits_ascii_sha256"],
        "",
    ]
    return "\n".join(lines)


def main():
    digits, metadata = certify_binary_digits()
    words = {j: int(digits[j:j+R], 2)
             for j in range(FIRST_START, BITS-R+1)}
    defects = []
    for mask in range(1, 1 << R):
        ones = sum((mask & word).bit_count() & 1 for word in words.values())
        zeros = len(words)-ones
        defects.append((min(ones, zeros), mask, zeros, ones))
    defect, witness, zeros, ones = min(defects)
    if defect <= (2*R-1)**2:
        raise ArithmeticError("The sufficient nonoverlap condition is not met")
    pairs = construct_pairs(words)
    outputs = verify_certificate(words, pairs)
    rows = [
        {"pair": i+1, "u_start": u, "u_bits": f"{words[u]:0{R}b}",
         "v_start": v, "v_bits": f"{words[v]:0{R}b}",
         "xor_difference_bits": f"{words[u]^words[v]:0{R}b}"}
        for i, (u, v) in enumerate(pairs)
    ]
    report = {
        "description": "Certified finite exact XOR bijection from paired pi blocks",
        "scope": "Finite example only; not verification of the asymptotic theorem",
        "indexing": "Zero-based fractional binary digit starts; start 0 is the first digit after the radix point",
        "certification": metadata,
        "window_family": {"block_length": R, "first_start": FIRST_START,
                          "last_start": BITS-R, "number_of_windows": len(words)},
        "affine_hyperplane_robustness": {
            "minimum_outside_count": defect,
            "witness_mask_bits": f"{witness:0{R}b}",
            "witness_parity_zero_count": zeros,
            "witness_parity_one_count": ones,
            "nonoverlap_sufficient_threshold_strictly_exceeded": (2*R-1)**2,
        },
        "pairs": rows,
        "verification": {"pair_difference_rank": R,
                         "all_16_blocks_pairwise_disjoint": True,
                         "binary_selection_seeds": 1 << R,
                         "distinct_xor_outputs": len(set(outputs)),
                         "each_8_bit_word_occurs_exactly_once": True,
                         "outputs_in_seed_order_bytes_sha256": sha256(bytes(outputs)).hexdigest()},
    }
    out = Path(__file__).resolve().parent
    report_path = out / "pi_block_example.json"
    table_path = out / "example_table.tex"
    report_path.write_text(json.dumps(report, indent=2)+"\n", encoding="utf-8")
    table_path.write_text(latex_table(rows, metadata, defect, len(words)), encoding="utf-8")
    print(f"Certified {BITS} binary fractional digits from {metadata['included_bbp_terms']} exact BBP terms.")
    print(f"Matching floors at scale 2^{BITS}: yes")
    print(f"Digit ASCII SHA-256: {metadata['binary_digits_ascii_sha256']}")
    print(f"Windows: {len(words)}; affine hyperplane defect: {defect} > {(2*R-1)**2}")
    print("Selected starts: " + "; ".join(f"({u}, {v})" for u, v in pairs))
    print("Sixteen selected blocks are pairwise disjoint; difference rank: 8")
    print("All 256 transversal choices give all 256 words exactly once.")
    print(f"Wrote {report_path.name} and {table_path.name}")


if __name__ == "__main__":
    main()

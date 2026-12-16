#!/usr/bin/env python3
"""Reproduce certified finite illustrations for pi_sparse_complexity.

The mathematical checks and digit certification use Python's standard library.
Matplotlib is optional, and is used only for the two figure files. Run:
    python3 verify.py
or, without that optional dependency:
    python3 verify.py --no-plot

Every displayed digit is certified by a rational interval, not by floating-point
agreement. The finite measurements are illustrations, not proofs of asymptotic
claims. See checks.json for the exact integer endpoints of the certificate.
"""
from __future__ import annotations

import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import sys

DIGIT_ALPHABET = "0123456789ABCDEF"
BASES = (2, 10, 16)


def ceil_div(a: int, b: int) -> int:
    return -(-a // b)


def atan_interval(q: int, scale: int) -> dict:
    """Integer L,U with L <= scale*atan(1/q) <= U.

    Each alternating term is enclosed between floor(scale/denominator) and its
    ceiling. The alternating-series remainder has the next term's sign and is
    no larger in magnitude. Stop once the first omitted term is below one unit.
    """
    lower = upper = 0
    k = 0
    power = q
    while True:
        denominator = (2 * k + 1) * power
        floor_term, remainder = divmod(scale, denominator)
        ceil_term = floor_term + bool(remainder)
        if floor_term == 0:
            if k % 2 == 0:
                upper += ceil_term
            else:
                lower -= ceil_term
            return {
                "q": q,
                "included_terms": k,
                "first_omitted_term_index": k,
                "tail_sign": 1 if k % 2 == 0 else -1,
                "tail_bound_scaled_units": ceil_term,
                "lower_scaled": lower,
                "upper_scaled": upper,
            }
        if k % 2 == 0:
            lower += floor_term
            upper += ceil_term
        else:
            lower -= ceil_term
            upper -= floor_term
        power *= q * q
        k += 1


def digit_string(value: int, base: int, length: int) -> str:
    answer = ["0"] * length
    for i in range(length - 1, -1, -1):
        value, digit = divmod(value, base)
        answer[i] = DIGIT_ALPHABET[digit]
    assert value == 0
    return "".join(answer)


def certify_pi_digits(length: int) -> tuple[dict, dict[int, str]]:
    # 16^length = 2^(4*length); this precision suffices for all three bases.
    bits = 4 * length + 128
    retries = 0
    while True:
        scale = 1 << bits
        a5 = atan_interval(5, scale)
        a239 = atan_interval(239, scale)
        lower = 16 * a5["lower_scaled"] - 4 * a239["upper_scaled"]
        upper = 16 * a5["upper_scaled"] - 4 * a239["lower_scaled"]
        assert 3 * scale < lower < upper < 4 * scale
        values = {}
        agreed = True
        for base in BASES:
            base_power = base ** length
            low_prefix = lower * base_power // scale
            high_prefix = upper * base_power // scale
            if low_prefix != high_prefix:
                agreed = False
                break
            values[base] = digit_string(low_prefix - 3 * base_power, base, length)
        if agreed:
            break
        bits += 64
        retries += 1

    def interval_record(record: dict) -> dict:
        return {
            key: (hex(value) if key in ("lower_scaled", "upper_scaled") else value)
            for key, value in record.items()
        }

    certificate = {
        "identity": "pi = 16 atan(1/5) - 4 atan(1/239)",
        "method": "termwise integer floor/ceiling and alternating-series tail",
        "scale": {"base": 2, "exponent": bits},
        "meaning": "lower_scaled_hex / 2^exponent <= pi <= upper_scaled_hex / 2^exponent",
        "lower_scaled_hex": hex(lower),
        "upper_scaled_hex": hex(upper),
        "width_scaled_units": upper - lower,
        "width_less_than_power_of_two": -(bits - (upper - lower).bit_length()),
        "arctangent_intervals": [interval_record(a5), interval_record(a239)],
        "precision_retries": retries,
        "floor_agreement": {},
    }
    for base in BASES:
        base_power = base ** length
        prefix = lower * base_power // scale
        assert prefix == upper * base_power // scale
        certificate["floor_agreement"][str(base)] = {
            "digits_after_radix_point": length,
            "floor_of_both_scaled_endpoints_hex": hex(prefix),
            "digits_file": f"digits_base{base}.txt",
            "sha256_of_ascii_file_including_final_newline": sha256(
                (values[base] + "\n").encode("ascii")
            ).hexdigest(),
        }
    return certificate, values


def suffix_array(word: tuple[int, ...] | list[int]) -> list[int]:
    """Exact prefix-doubling suffix array, with no probabilistic hashes."""
    n = len(word)
    if not n:
        return []
    order = list(range(n))
    ranks = list(word)
    width = 1
    while True:
        order.sort(key=lambda i: (ranks[i], ranks[i + width] if i + width < n else -1))
        new_ranks = [0] * n
        classes = 0
        previous = None
        for i in order:
            key = (ranks[i], ranks[i + width] if i + width < n else -1)
            if previous is not None and key != previous:
                classes += 1
            new_ranks[i] = classes
            previous = key
        ranks = new_ranks
        if classes == n - 1:
            return order
        width *= 2


def lcp_array(word: tuple[int, ...] | list[int], order: list[int]) -> list[int]:
    """Kasai LCP: result[j] compares order[j-1] and order[j], with result[0]=0."""
    n = len(word)
    ranks = [0] * n
    for j, i in enumerate(order):
        ranks[i] = j
    lcp = [0] * n
    common = 0
    for i in range(n):
        rank = ranks[i]
        if rank == 0:
            common = 0
            continue
        previous = order[rank - 1]
        while i + common < n and previous + common < n and word[i + common] == word[previous + common]:
            common += 1
        lcp[rank] = common
        if common:
            common -= 1
    return lcp


def repeat_data(word: tuple[int, ...] | list[int]) -> dict:
    order = suffix_array(word)
    lcp = lcp_array(word, order)
    length = max(lcp, default=0)
    witness = None
    if length:
        pairs = [tuple(sorted((order[j - 1] + 1, order[j] + 1)))
                 for j in range(1, len(order)) if lcp[j] == length]
        witness = min(pairs)
        i, j = witness
        assert word[i - 1:i - 1 + length] == word[j - 1:j - 1 + length]
    return {"length": length, "starts_one_based": witness}


def finite_complexities(word: list[int], maximum: int) -> list[dict]:
    order = suffix_array(word)
    lcp = lcp_array(word, order)
    n_total = len(word)
    # Equal n-prefixes form contiguous suffix-array classes. Every adjacent
    # LCP >= n merges exactly two starts into the same class.
    return [{"word_length": n,
             "distinct_factors": n_total - n + 1 - sum(value >= n for value in lcp)}
            for n in range(1, maximum + 1)]


def brute_longest_repeat(word: tuple[int, ...]) -> int:
    best = 0
    for i in range(len(word)):
        for j in range(i + 1, len(word)):
            common = 0
            while j + common < len(word) and word[i + common] == word[j + common]:
                common += 1
            best = max(best, common)
    return best


def integer_value(word: tuple[int, ...] | list[int], base: int) -> int:
    result = 0
    for digit in word:
        result = base * result + digit
    return result


def polynomial_add(*polynomials: list[int]) -> list[int]:
    answer = [0] * max(map(len, polynomials), default=0)
    for p in polynomials:
        for i, coefficient in enumerate(p):
            answer[i] += coefficient
    while answer and answer[-1] == 0:
        answer.pop()
    return answer


def polynomial_multiply(*polynomials: list[int]) -> list[int]:
    answer = [1]
    for p in polynomials:
        next_answer = [0] * (len(answer) + len(p) - 1)
        for i, left in enumerate(answer):
            for j, right in enumerate(p):
                next_answer[i + j] += left * right
        answer = next_answer
    return answer


def polynomial_scale(scalar: int, p: list[int]) -> list[int]:
    return [scalar * value for value in p]


def prime_divisors(n: int) -> list[int]:
    answer = []
    prime = 2
    while prime * prime <= n:
        if n % prime == 0:
            answer.append(prime)
            while n % prime == 0:
                n //= prime
        prime += 1
    if n > 1:
        answer.append(n)
    return answer


def padic_abs(n: int, prime: int) -> Fraction:
    assert n != 0
    power = 1
    while n % prime == 0:
        n //= prime
        power *= prime
    return Fraction(1, power)


def run_exact_checks() -> dict:
    results = {}
    t = Fraction(1, 5)
    t2 = 2 * t / (1 - t * t)
    t4 = 2 * t2 / (1 - t2 * t2)
    tangent = (t4 - Fraction(1, 239)) / (1 + t4 / 239)
    assert tangent == 1
    results["machin_tangent_identity"] = "passed; tan(4 atan(1/5)-atan(1/239)) = 1 exactly"

    words = [((), 0)]
    for n in range(1, 9):
        for word in product(range(2), repeat=n):
            longest = repeat_data(word)["length"]
            assert longest == brute_longest_repeat(word)
            sa = suffix_array(word)
            lcps = lcp_array(word, sa)
            for ell in range(1, n + 1):
                via_lcp = n - ell + 1 - sum(value >= ell for value in lcps)
                assert via_lcp == len({word[i:i + ell] for i in range(n - ell + 1)})
            words.append((word, longest))
    results["suffix_array_and_complexity"] = {
        "status": "passed", "binary_words_including_empty": len(words), "maximum_length": 8}

    hamming_checks = 0
    rational_checks = 0
    for word, longest in words:
        n = len(word)
        for ell in range(1, n + 1):
            for i in range(n - ell + 1):
                for j in range(i + 1, n - ell + 1):
                    distance = sum(word[i + k] != word[j + k] for k in range(ell))
                    assert ell + 1 <= (distance + 1) * (longest + 1)
                    hamming_checks += 1
                    if distance == 0:
                        a, v = i, j - i
                        u = integer_value(word[:a], 2)
                        v_value = integer_value(word[a:a + v], 2)
                        numerator = u * (2 ** v - 1) + v_value
                        denominator = 2 ** a * (2 ** v - 1)
                        periodic_value = Fraction(numerator, denominator)
                        terminating_value = Fraction(integer_value(word, 2), 2 ** n)
                        assert abs(terminating_value - periodic_value) <= Fraction(1, 2 ** (a + v + ell))
                        assert abs(terminating_value * denominator - numerator) <= Fraction(1, 2 ** ell)
                        rational_checks += 1
    results["hamming_inequality"] = {"status": "passed", "factor_pairs": hamming_checks}
    results["periodic_rational_bound"] = {
        "status": "passed", "equal_factor_pairs": rational_checks,
        "note": "includes overlapping occurrences and maximal-digit periodic tails"}

    predictor_checks = 0
    for states in (1, 2):
        for outputs in product(range(2), repeat=states):
            for transition in product(range(states), repeat=2 * states):
                for initial in range(states):
                    for word, longest in words:
                        if not word or len(word) > 7:
                            continue
                        state, errors = initial, 0
                        for digit in word:
                            errors += outputs[state] != digit
                            state = transition[2 * state + digit]
                        assert len(word) + 1 <= (errors + 1) * (states + longest + 1)
                        predictor_checks += 1
    results["state_error_inequality"] = {
        "status": "passed", "runs": predictor_checks,
        "scope": "all binary words of lengths 1..7; all 1- and 2-state binary predictors and initial states"}

    cancellation_checks = 0
    for base in range(2, 21):
        for a in range(7):
            for v in range(1, 7):
                finite_product = Fraction(1)
                for prime in prime_divisors(base):
                    finite_product *= padic_abs(base ** (a + v), prime) * padic_abs(base ** a, prime)
                assert finite_product == Fraction(1, base ** (2 * a + v))
                cancellation_checks += 1
    results["finite_place_cancellation"] = {"status": "passed", "cases": cancellation_checks}

    aa, bb, cc, dd = [1, 8], [4, 8], [5, 8], [6, 8]
    lhs = polynomial_add(
        polynomial_scale(4, polynomial_multiply(bb, cc, dd)),
        polynomial_scale(-2, polynomial_multiply(aa, cc, dd)),
        polynomial_scale(-1, polynomial_multiply(aa, bb, dd)),
        polynomial_scale(-1, polynomial_multiply(aa, bb, cc)),
    )
    rhs = polynomial_add(
        polynomial_scale(6, polynomial_multiply(cc, dd)),
        polynomial_scale(4, polynomial_multiply(bb, dd)),
        polynomial_scale(5, polynomial_multiply(bb, cc)),
    )
    assert lhs == rhs
    for ell in range(1, 101):
        rr = Fraction(4, 8 * ell + 1) - Fraction(2, 8 * ell + 4) - Fraction(1, 8 * ell + 5) - Fraction(1, 8 * ell + 6)
        assert 0 < rr <= Fraction(15, 64 * ell * ell)
    results["bbp_positive_identity"] = {
        "status": "passed",
        "method": "exact polynomial identity after clearing denominators",
        "cleared_numerator_coefficients_low_to_high": lhs,
        "identity": "R(l)=6/((8l+1)(8l+4))+4/((8l+1)(8l+5))+5/((8l+1)(8l+6))",
        "consequence": "0<R(l)<=15/(64*l^2) for l>=1; T_n<=1/(64*(n+1)^2) for n>=0",
    }
    return results


def write_tex(path: Path, measurements: dict, length: int, sizes: list[int]) -> None:
    lines = [
        "% Generated by verify.py. Certified finite data; not an asymptotic proof.",
        r"\begin{table}[tbp]", r"\centering\small",
        r"\begin{tabular}{rrrr}", r"\toprule",
        r"$N$ & $L_2(N)$ & $L_{10}(N)$ & $L_{16}(N)$ \\", r"\midrule",
    ]
    for n in sizes:
        row = [str(n)] + [str(measurements[str(base)]["longest_repeated_factors"][str(n)]["length"]) for base in BASES]
        lines.append(" & ".join(row) + r" \\")
    lines += [r"\bottomrule", r"\end{tabular}",
              r"\caption{Longest repeated-factor lengths in certified finite prefixes of $\pi$. Both occurrences must fit in the first $N$ digits; overlaps are allowed.}",
              r"\label{tab:finite-repeats}", r"\end{table}", "",
              r"\begin{table}[tbp]", r"\centering\small", r"\begin{tabular}{rrrrr}", r"\toprule",
              r"$n$ & $P_2(n;" + str(length) + r")$ & $P_{10}(n;" + str(length) + r")$ & $P_{16}(n;" + str(length) + r")$ & Binary upper bound \\",
              r"\midrule"]
    maximum = len(measurements["2"]["finite_complexity"])
    for index in range(maximum):
        n = index + 1
        row = [str(n)] + [str(measurements[str(base)]["finite_complexity"][index]["distinct_factors"]) for base in BASES]
        row.append(str(min(2 ** n, length - n + 1)))
        lines.append(" & ".join(row) + r" \\")
    lines += [r"\bottomrule", r"\end{tabular}",
              r"\caption{Finite factor complexity: $P_b(n;" + str(length) + r")$ counts only factors fully contained in the certified prefix. It is bounded above by $\min(b^n," + str(length) + r"-n+1)$ and is a lower bound for the complexity of the infinite digit word.}",
              r"\label{tab:finite-complexity}", r"\end{table}", ""]
    path.write_text("\n".join(lines), encoding="utf-8")


def make_figure(directory: Path, measurements: dict, length: int, sizes: list[int]) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FixedLocator, FuncFormatter, MaxNLocator
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 8.5,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.labelcolor": "#243B4A", "text.color": "#18354D",
        "xtick.color": "#516578", "ytick.color": "#516578",
        "axes.edgecolor": "#CCD5DD", "grid.color": "#E2E8ED",
        "pdf.fonttype": 42, "ps.fonttype": 42,
    })
    fig, (left, right) = plt.subplots(1, 2, figsize=(7.4, 3.9))
    colors = {2: "#18354D", 10: "#087F8C", 16: "#C26D2D"}
    for base in BASES:
        ratios = [measurements[str(base)]["longest_repeated_factors"][str(n)]["length"] / n for n in sizes]
        left.plot(sizes, ratios, marker="o", markersize=4, linewidth=1.8,
                  color=colors[base], label=f"Base {base}")
    left.set_xscale("log", base=2)
    left.xaxis.set_major_locator(FixedLocator(sizes))
    left.xaxis.set_major_formatter(FuncFormatter(lambda value, pos: f"{int(value):,}"))
    left.set_xlabel("Prefix length N")
    left.set_ylabel(r"$L_b(N)/N$")
    left.set_ylim(bottom=0)
    left.grid(axis="y", linewidth=0.65)
    left.set_title("A. Repetition in finite prefixes", loc="left", fontsize=9, fontweight="bold", pad=12)
    left.legend(frameon=False, fontsize=8)
    ns = [item["word_length"] for item in measurements["2"]["finite_complexity"]]
    ps = [item["distinct_factors"] for item in measurements["2"]["finite_complexity"]]
    cap = [min(2 ** n, length - n + 1) for n in ns]
    right.plot(ns, cap, linestyle="--", linewidth=1.6, color="#A2ADB7", label="Finite upper bound")
    right.plot(ns, ps, marker="o", markersize=3.8, linewidth=1.8, color="#087F8C", label="Certified binary prefix")
    right.set_yscale("log", base=2)
    right.set_xlabel("Factor length n")
    right.set_ylabel("Distinct binary factors")
    right.xaxis.set_major_locator(MaxNLocator(integer=True, nbins=10))
    right.yaxis.set_major_locator(FixedLocator([2 ** j for j in (1, 3, 5, 7, 9, 11, 12)]))
    right.yaxis.set_major_formatter(FuncFormatter(lambda value, pos: f"{int(value):,}"))
    right.grid(axis="y", linewidth=0.65)
    right.set_title(f"B. Binary factors (N = {length:,})", loc="left", fontsize=9, fontweight="bold", pad=12)
    right.legend(frameon=False, fontsize=7.2, loc="lower right")
    fig.suptitle(r"Certified finite prefixes of $\pi$", x=0.092, ha="left", fontsize=13, fontweight="bold", y=0.97)
    fig.text(0.092, 0.025,
             f"{length:,} digits per base, certified by exact rational intervals.\nFinite measurements do not prove the asymptotic theorems.",
             fontsize=7.2, color="#516578", linespacing=1.5)
    fig.subplots_adjust(left=0.092, right=0.982, top=0.79, bottom=0.23, wspace=0.36)
    directory.mkdir(parents=True, exist_ok=True)
    fig.savefig(directory / "finite_prefixes.pdf", metadata={"CreationDate": None, "ModDate": None,
                "Title": "Certified finite prefixes of pi", "Author": "verify.py"})
    fig.savefig(directory / "finite_prefixes.png", dpi=190, metadata={"Software": "verify.py"})
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--digits", type=int, default=4096)
    parser.add_argument("--no-plot", action="store_true")
    args = parser.parse_args()
    if args.digits < 64:
        parser.error("--digits must be at least 64")
    output = Path(__file__).resolve().parent
    exact_checks = run_exact_checks()
    certificate, strings = certify_pi_digits(args.digits)
    if args.digits >= 64:
        assert strings[10].startswith("14159265358979323846264338327950288419716939937510")
        assert strings[16].startswith("243F6A8885A308D313198A2E03707344A4093822299F31D0082EFA98EC4E6C8945")
    sizes = [2 ** exponent for exponent in range(6, args.digits.bit_length()) if 2 ** exponent <= args.digits]
    if sizes[-1] != args.digits:
        sizes.append(args.digits)
    measurements = {}
    for base, digits in strings.items():
        (output / f"digits_base{base}.txt").write_text(digits + "\n", encoding="ascii")
        word = [DIGIT_ALPHABET.index(digit) for digit in digits]
        measurements[str(base)] = {
            "digits_certified": args.digits,
            "prefix": digits[:64],
            "longest_repeated_factors": {str(n): repeat_data(word[:n]) for n in sizes},
            "finite_complexity": finite_complexities(word, min(20, args.digits)),
        }
    write_tex(output / "finite_data.tex", measurements, args.digits, sizes)
    figure_status = "not requested"
    if not args.no_plot:
        try:
            make_figure(output / "figures", measurements, args.digits, sizes)
            figure_status = "created"
        except ImportError:
            figure_status = "not created: optional matplotlib is unavailable"
    report = {
        "scope": "Exact certification and finite illustrations, not a verification of the Subspace Theorem or asymptotic conclusions.",
        "pi_certificate": certificate,
        "exact_checks": exact_checks,
        "measurements": measurements,
        "figure_status": figure_status,
    }
    (output / "checks.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    lines = ["CERTIFIED FINITE ILLUSTRATIONS FOR PI SPARSE COMPLEXITY", "",
             "The mathematical calculations use only Python's standard library.",
             "Figures use matplotlib. These checks do not prove any asymptotic result.", "",
             "DIGIT CERTIFICATE",
             f"Machin interval scale: 2^{certificate['scale']['exponent']}.",
             f"Interval width: {certificate['width_scaled_units']} scale units.",
             f"Interval width is less than 2^{certificate['width_less_than_power_of_two']}.",
             "Exact interval endpoints and term counts are in checks.json.",
             "The floors of both endpoints multiplied by b^4096 agree for every listed base.".replace("4096", str(args.digits)),
             ""]
    for base in BASES:
        record = certificate["floor_agreement"][str(base)]
        lines += [f"Base {base}: {args.digits} digits certified.",
                  f"First 64 digits: {strings[base][:64]}",
                  f"SHA256 {record['digits_file']}: {record['sha256_of_ascii_file_including_final_newline']}", ""]
    lines += ["LONGEST REPEATED FACTORS (overlaps allowed)", "N       base 2  base 10  base 16"]
    for n in sizes:
        values = [measurements[str(base)]["longest_repeated_factors"][str(n)]["length"] for base in BASES]
        lines.append(f"{n:<7} {values[0]:>6}  {values[1]:>7}  {values[2]:>7}")
    lines += ["", "EXACT CHECKS"]
    for name, result in exact_checks.items():
        lines.append(f"{name}: {json.dumps(result, sort_keys=True)}")
    lines += ["", f"Figure status: {figure_status}",
              "Reproduce: python3 verify.py", "Standard-library only: python3 verify.py --no-plot", ""]
    (output / "checks.txt").write_text("\n".join(lines), encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()

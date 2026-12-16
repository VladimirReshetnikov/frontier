#!/usr/bin/env python3
"""Exact finite verification for the pair-swap universality paper.

Python >=3.10, standard library only.  The asymptotic theorem is proved in
paper.tex; finite enumeration is a check of identities and normalizations.
No downloaded repository program is executed by this verifier.
"""
from __future__ import annotations
import argparse
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb, prod
from pathlib import Path
import json
import time


def rank(rows):
    piv = {}
    for v in rows:
        while v:
            bit = v.bit_length() - 1
            if bit in piv:
                v ^= piv[bit]
            else:
                piv[bit] = v
                break
    return len(piv)


def canonical(rows, width):
    """Reduced row echelon form, with pivots ordered from low bit to high bit."""
    a = list(rows)
    k = 0
    for col in range(width):
        pivot = next((j for j in range(k, len(a)) if (a[j] >> col) & 1), None)
        if pivot is None:
            continue
        a[k], a[pivot] = a[pivot], a[k]
        for j in range(len(a)):
            if j != k and ((a[j] >> col) & 1):
                a[j] ^= a[k]
        k += 1
        if k == len(a):
            break
    return tuple(a[:k])


def orthogonal(n):
    """Exhaustively enumerate orthonormal row bases; no random sampling."""
    odd = [v for v in range(1 << n) if v.bit_count() % 2]

    def rec(rows, candidates):
        if len(rows) == n:
            yield tuple(rows)
            return
        for v in candidates:
            yield from rec(rows + [v], [w for w in candidates if not ((v & w).bit_count() % 2)])

    yield from rec([], odd)


def swapped(row, mask, n):
    low = row & ((1 << n) - 1)
    high = row >> n
    delta = (low ^ high) & mask
    return (low ^ delta) | ((high ^ delta) << n)


def gaussian_binomial(b, j):
    if j < 0 or j > b:
        return 0
    return prod((1 << b) - (1 << i) for i in range(j)) // prod((1 << j) - (1 << i) for i in range(j))


def orthogonal_order(n):
    ans = 1
    for m in range(2, n + 1):
        ans *= (1 << (m - 1)) - (m % 2)
    return ans


def serialize_fraction(x):
    return {"exact": str(x), "decimal": float(x)}


def exhaustive_codes(max_n):
    output = []
    for n in range(1, max_n + 1):
        started = time.monotonic()
        codes_by_t = [Counter() for _ in range(n + 1)]
        codes = codes_by_t[n]
        principal_counts_by_t = [0] * (n + 1)
        finite_profile_sums = [F(0) for _ in range(n + 1)]
        nullities = {s: Counter() for s in range(n + 1)}
        matrix_count = 0
        complement_checks = 0
        for q in orthogonal(n):
            matrix_count += 1
            assert all(((q[i] & q[j]).bit_count() & 1) == (i == j) for i in range(n) for j in range(n))
            rows = [(1 << i) | (q[i] << n) for i in range(n)]
            local = []
            for mask in range(1 << n):
                c = canonical([swapped(row, mask, n) for row in rows], 2 * n)
                for t in range(mask.bit_length(), n + 1):
                    codes_by_t[t][c] += 1
                dim = mask.bit_count()
                b = dim - rank([q[i] & mask for i in range(n) if (mask >> i) & 1])
                nullities[dim][b] += 1
                local.append(b)
                if b == 0:
                    for t in range(mask.bit_length(), n + 1):
                        principal_counts_by_t[t] += 1
            p_for_profile = F(orthogonal_order(n), prod((1 << i) + 1 for i in range(1, n)))
            for t in range(n + 1):
                information = sum(b == 0 for b in local[:1 << t])
                finite_profile_sums[t] += max(F(0), 1 - (1 << t) * p_for_profile / information)
            for mask, b in enumerate(local):
                assert b == local[((1 << n) - 1) ^ mask]
                complement_checks += 1
        total = prod((1 << i) + 1 for i in range(1, n))
        assert matrix_count == orthogonal_order(n)
        assert len(codes) == total
        assert all(rank(c) == n and all(not ((u & v).bit_count() & 1) for u in c for v in c) for c in codes)
        samples = matrix_count * (1 << n)
        p = F(matrix_count, total)
        tv = sum(abs(F(count, samples) - F(1, total)) for count in codes.values()) / 2
        variance = sum((F(count * total, samples) - 1) ** 2 for count in codes.values()) / total
        a_average = F(sum(hist[0] for hist in nullities.values()), samples)
        assert variance == a_average / p - 1
        assert tv * tv <= variance / 4
        partial_checks = []
        for t in range(n + 1):
            cts = codes_by_t[t]
            sample_t = matrix_count * (1 << t)
            # Include the uniformly distributed codes outside sampler support.
            tv_t = (sum(abs(F(c, sample_t) - F(1, total)) for c in cts.values())
                    + F(total - len(cts), total)) / 2
            var_t = F(total * sum(c * c for c in cts.values()), sample_t ** 2) - 1
            A_t = F(principal_counts_by_t[t], sample_t)
            assert var_t == A_t / p - 1
            assert tv_t == finite_profile_sums[t] / matrix_count
            assert tv_t * tv_t <= var_t / 4
            epsilon_squared = F(64) * F(3, 4) ** t * (1 + F(2) ** (t - n))
            assert tv_t * tv_t <= epsilon_squared
            k = n - t
            W = (((1 << n) - 1) ^ ((1 << t) - 1)) << n
            complement_W = ((1 << (2 * n)) - 1) ^ W
            ys = Counter()
            for c in codes:
                dim = n - rank([row & complement_W for row in c])
                ys[(1 << dim) - 1] += 1
            mu_obstruction = F(sum(count for y, count in ys.items() if y), total)
            assert tv_t >= mu_obstruction
            if n >= 3 and k >= 2:
                mean_y = F(sum(y * count for y, count in ys.items()), total)
                fact2_y = F(sum(y * (y - 1) * count for y, count in ys.items()), total)
                assert mean_y == F((1 << (k - 1)) - 1, (1 << (n - 1)) + 1)
                if k % 2:
                    pairs = ((1 << (k - 1)) - 1) * ((1 << (k - 2)) - 2)
                else:
                    pairs = ((1 << (k - 1)) - 2) * ((1 << (k - 2)) - 1)
                assert fact2_y == F(pairs, ((1 << (n - 1)) + 1) * ((1 << (n - 2)) + 1))
            partial_checks.append({"t": t, "sampler_support_size": len(cts),
                                   "total_variation": serialize_fraction(tv_t),
                                   "relative_variance": str(var_t),
                                   "untouched_coordinate_obstruction_probability": str(mu_obstruction),
                                   "exact_profile_identity": "passed"})
        direct_information_checks = 0
        # A separate projection-rank calculation checks the exact density.
        if n <= 5:
            for c, count in codes.items():
                information_count = 0
                for mask in range(1 << n):
                    trans = mask | ((((1 << n) - 1) ^ mask) << n)
                    information_count += rank([row & trans for row in c]) == n
                assert count == information_count
                direct_information_checks += 1
        moments = []
        for s, hist in nullities.items():
            denominator = matrix_count * comb(n, s)
            assert sum(hist.values()) == denominator
            moments.append({"support_size": s, "invertibility": str(F(hist[0], denominator)),
                            "nullity_counts": dict(sorted(hist.items()))})
        entry = {
            "n": n, "length": 2 * n, "self_dual_codes": total,
            "orthogonal_matrices": matrix_count, "sampler_inputs": samples,
            "chart_probability": serialize_fraction(p),
            "total_variation": serialize_fraction(tv),
            "relative_information_count_variance": serialize_fraction(variance),
            "principal_nullity_complement_checks": complement_checks,
            "independent_information_count_checks": direct_information_checks,
            "information_count_histogram": dict(sorted(Counter(codes.values()).items())),
            "partial_swap_checks": partial_checks,
            "principal_minor_counts": moments,
            "elapsed_seconds": round(time.monotonic() - started, 3),
        }
        print(f"n={n}: {total} self-dual codes; {matrix_count} orthogonal matrices; TV={tv}", flush=True)
        output.append(entry)
    return output


def gram_frame_checks(max_m=5):
    checks = 0
    matrices = 0
    for m in range(1, max_m + 1):
        for j in range(1, min(3, m) + 1):
            regular, full = Counter(), Counter()
            for columns in product(range(1 << m), repeat=j):
                matrices += 1
                if rank(columns) != j:
                    continue
                h = tuple((columns[a] & columns[b]).bit_count() & 1 for a in range(j) for b in range(a, j))
                full[h] += 1
                if rank(columns + ((1 << m) - 1,)) == j + 1:
                    regular[h] += 1
            main = F(2) ** (m * j - j * (j + 1) // 2)
            delta = F(4 * (4 ** j - 1), 3 * 2 ** m)
            for h in product((0, 1), repeat=j * (j + 1) // 2):
                assert main * (1 - delta) <= regular[h] <= main
                assert regular[h] <= full[h] <= main * (1 + F(2) ** (2 * j - m))
                checks += 1
    return {"ambient_dimensions": [1, max_m], "maximum_frame_rank": 3,
            "matrices_examined": matrices, "gram_fibres_checked": checks}


def inversion_checks():
    checks = 0
    for b in range(41):
        previous = None
        for j in range(46):
            lhs = sum((-1) ** k * 2 ** (k * (k - 1) // 2) * gaussian_binomial(b, k) for k in range(j + 1))
            rhs = 1 if b == 0 else (-1) ** j * 2 ** (j * (j + 1) // 2) * gaussian_binomial(b - 1, j)
            assert lhs == rhs
            if previous is not None:
                assert min(lhs, previous) <= (b == 0) <= max(lhs, previous)
            previous = lhs
            checks += 1
    series_bound = F(2 + 2 + 1) + F(1, 4) + F(1, 30)
    assert series_bound < F(11, 2)
    assert all(s - (s // 2) * (s // 2 + 1) // 2 <= 2 for s in range(4, 1001))
    return {"q_bonferroni_identities": checks, "series_upper_bound": str(series_bound),
            "gamma_lower_bound": "9/32", "truncation_bound_checked_through": 1000}


def numerical_bounds():
    gamma = prod(1 - 2.0 ** -j for j in range(1, 100))
    bounds = []
    for n in (16, 32, 64, 96, 128, 192, 256):
        # The square of the theorem bound is rational: 128*(3/4)^n.
        square = F(128) * F(3, 4) ** n
        bounds.append({"n": n, "length": 2 * n,
                       "tv_upper_bound": min(1.0, float(square) ** .5),
                       "unclipped_bound_squared_exact": str(square)})
    return {"gamma_approximation": gamma, "raw_chart_tv_limit": 1 - gamma, "bounds": bounds}


def fixed_swap_profiles(max_t=4):
    # Certified rational bracket for gamma; the product tail is >=1-sum.
    upper = prod(F((1 << j) - 1, 1 << j) for j in range(1, 81))
    lower = upper * (1 - F(1, 1 << 80))
    output = []
    for t in range(max_t + 1):
        hist = Counter()
        for rows in product(range(1 << t), repeat=t):
            number = 0
            for mask in range(1 << t):
                dim = mask.bit_count()
                number += rank([rows[i] & mask for i in range(t) if (mask >> i) & 1]) == dim
            hist[number] += 1
        A = F(0)
        B = F(0)
        for number, count in hist.items():
            if number > (1 << t) * upper:
                A += F(count, 1 << (t * t))
                B += F((1 << t) * count, (1 << (t * t)) * number)
            else:
                assert number < (1 << t) * lower
        if t == 0:
            assert (A, B) == (F(1), F(1))
        if t == 1:
            assert (A, B) == (F(1), F(3, 2))
        if t == 2:
            assert (A, B) == (F(13, 16), F(21, 16))
        output.append({"t": t, "matrices_enumerated": 1 << (t * t),
                       "nonsingular_principal_minor_count_histogram": dict(sorted(hist.items())),
                       "formula": f"({A}) - ({B}) * gamma",
                       "constant_coefficient": str(A), "gamma_coefficient": str(B),
                       "certified_lower": str(A - B * upper),
                       "certified_upper": str(A - B * lower),
                       "decimal": float(A - B * upper)})
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-n", type=int, default=6)
    parser.add_argument("--output", type=Path, default=Path(__file__).resolve().parents[1] / "results" / "verification.json")
    args = parser.parse_args()
    if not 1 <= args.max_n <= 6:
        parser.error("--max-n must be 1 through 6 (exhaustive cost grows rapidly)")
    report = {"status": "passed", "arithmetic": "exact integers and rational numbers except illustrative decimals",
              "scope": "finite verification, not a formal proof of the all-n theorem",
              "exhaustive_codes": exhaustive_codes(args.max_n),
              "gram_frames": gram_frame_checks(), "inversion": inversion_checks(),
              "numerical_bounds": numerical_bounds(),
              "fixed_swap_limiting_profiles": fixed_swap_profiles()}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2) + "\n")
    print(f"All checks passed; results: {args.output}", flush=True)


if __name__ == "__main__":
    main()

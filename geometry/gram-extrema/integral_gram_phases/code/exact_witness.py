#!/usr/bin/env python3
"""Exact compressed witnesses for the rank-two minor-energy phase theorem.

Only integer arithmetic and the Python standard library are used.
The output has at most twelve distinct primitive column vectors; the
multiplicities encode the full matrix without expanding its n columns.
"""

from __future__ import annotations

import argparse
from fractions import Fraction
import json
from math import gcd, isqrt
from pathlib import Path


def choose2(x: int) -> int:
    return x * (x - 1) // 2


def ceildiv(a: int, b: int) -> int:
    assert a >= 0 and b > 0
    return (a + b - 1) // b


def ceilsqrt(x: int) -> int:
    r = isqrt(x)
    return r + (r * r != x)


def two_squares(x: int) -> tuple[int, int] | None:
    """Find a^2+b^2=x by a monotone two-pointer search, if possible."""
    a, b = 0, isqrt(x)
    while a <= b:
        value = a * a + b * b
        if value == x:
            return a, b
        if value < x:
            a += 1
        else:
            b -= 1
    return None


def four_squares(x: int) -> tuple[int, int, int, int]:
    """Deterministic exact four-square decomposition.

    Strip powers of four. If the remaining integer is 7 mod 8, reserve
    one square equal to 1; otherwise reserve 0. Legendre's three-square
    criterion then guarantees that the remaining three-square search
    succeeds. The finite search uses O(x) time and O(1) extra memory.
    """
    assert x >= 0
    original = x
    if x == 0:
        return 0, 0, 0, 0
    scale = 1
    while x % 4 == 0:
        x //= 4
        scale *= 2
    a = int(x % 8 == 7)
    remainder = x - a * a
    for b in range(isqrt(remainder) + 1):
        pair = two_squares(remainder - b * b)
        if pair is not None:
            answer = (scale * a, scale * b, scale * pair[0], scale * pair[1])
            assert sum(v * v for v in answer) == original
            return answer
    raise AssertionError("Legendre's three-square criterion was violated")


def envelope(n: int, z: int) -> int:
    t = choose2(n) - z
    return max(t, 4 * t - 3 * (n * n // 3))


def phase(c: Fraction) -> Fraction:
    return max(Fraction(1, 2) - c, 1 - 4 * c)


def make_witness(n: int, z: int) -> dict:
    """Construct and verify an exact-z witness, when the explicit gates hold.

    Gates are guaranteed for all sufficiently large members of any integer
    sequence z/n^2 -> c in [5/36, 1/2). They are also guaranteed uniformly
    for 5/36 <= z/n^2 <= 1/2-eta and n >= max(40000,(20/eta)^2).
    """
    if not (isinstance(n, int) and isinstance(z, int) and n >= 2 and 0 <= z <= choose2(n)):
        raise ValueError("Require integer n >= 2 and 0 <= z <= n(n-1)/2")
    shortfall_numerator = max(0, 5 * n * n - 36 * z)
    m = ceilsqrt(2 * n) + ceildiv(shortfall_numerator, 36 * n)
    N = n - 8 * m
    target = z - 4 * m * (m - 1)
    if 100 * m > n:
        raise ValueError(f"Explicit sufficient gate fails: 100 M <= n (M={m})")
    if not (N >= 2 and target <= choose2(N)):
        raise ValueError("Explicit sufficient gate fails: target <= binom(N,2)")

    # Four directions, with balanced mod-2 class sizes a,b,k+(third-k).
    a, b, third = N // 3, (N + 1) // 3, (N + 2) // 3
    assert a + b + third == N
    k_start = (third + 1) // 2

    def zeros_four(k: int) -> int:
        return choose2(a) + choose2(b) + choose2(k) + choose2(third - k)

    minimum = zeros_four(k_start)
    assert target >= minimum
    if target <= zeros_four(third):
        lo, hi = k_start, third
        while lo < hi:
            mid = (lo + hi + 1) // 2
            if zeros_four(mid) <= target:
                lo = mid
            else:
                hi = mid - 1
        counts = [a, b, lo, third - lo]
        base_z = zeros_four(lo)
        family = "four directions"
    else:
        # Three directions. zeros_three(l) decreases on 0 <= l <= N/3.
        def zeros_three(ell: int) -> int:
            return choose2(N) - 2 * N * ell + 3 * ell * ell

        lo, hi = 0, N // 3
        assert zeros_three(hi) <= target
        while lo < hi:
            mid = (lo + hi) // 2
            if zeros_three(mid) <= target:
                hi = mid
            else:
                lo = mid + 1
        counts = [N - 2 * lo, lo, lo, 0]
        base_z = zeros_three(lo)
        family = "three directions"

    deficit = target - base_z
    assert 0 <= deficit < 2 * N < m * m
    squares = four_squares(deficit)
    vectors = [(1, 0), (0, 1), (1, 1), (1, -1)]
    reserve_pairs = [
        ((1, 2), (2, 1)),
        ((1, -2), (2, -1)),
        ((1, 3), (3, 1)),
        ((1, -3), (3, -1)),
    ]
    for pair, x in zip(reserve_pairs, squares):
        assert 0 <= x < m
        vectors.extend(pair)
        counts.extend([m + x, m - x])
    assert len(vectors) == len(counts) == 12
    assert all(gcd(abs(x), abs(y)) == 1 for x, y in vectors)
    assert sum(counts) == n

    # Independent formulas: direct Gram determinant, pairwise minor energy,
    # zero count, determinantal divisor, parity classes, and defect identity.
    gram00 = sum(c * x * x for c, (x, y) in zip(counts, vectors))
    gram01 = sum(c * x * y for c, (x, y) in zip(counts, vectors))
    gram11 = sum(c * y * y for c, (x, y) in zip(counts, vectors))
    energy = gram00 * gram11 - gram01 * gram01
    energy_pairs = 0
    zero_pairs = sum(choose2(c) for c in counts)
    divisor = 0
    odd_count = 0
    square_excess = 0
    for i, ((x, y), c) in enumerate(zip(vectors, counts)):
        for (u, v), d in zip(vectors[i + 1 :], counts[i + 1 :]):
            determinant = x * v - y * u
            if not (c and d):
                continue
            assert determinant != 0  # all twelve directions are distinct
            divisor = gcd(divisor, abs(determinant))
            energy_pairs += c * d * determinant * determinant
            if determinant % 2:
                odd_count += c * d
                square_excess += c * d * (determinant * determinant - 1)
            else:
                square_excess += c * d * (determinant * determinant - 4)
    assert zero_pairs == z
    assert divisor == 1 and energy > 0
    assert energy == energy_pairs
    t = choose2(n) - z
    defect = energy - (4 * t - 3 * (n * n // 3))
    assert defect == 3 * (n * n // 3 - odd_count) + square_excess >= 0
    assert envelope(N, base_z) <= envelope(n, z) <= energy
    reserve_shift = 3 * squares[0] + 3 * squares[1] + 8 * squares[2] + 8 * squares[3]
    assert reserve_shift * reserve_shift <= 146 * deficit
    assert energy <= envelope(n, z) + 64 * n * m

    return {
        "n": n,
        "z": z,
        "density_exact": str(Fraction(z, n * n)),
        "energy": energy,
        "energy_over_n_squared": str(Fraction(energy, n * n)),
        "phase_value_exact": str(phase(Fraction(z, n * n))),
        "lower_envelope": envelope(n, z),
        "proven_upper_bound": envelope(n, z) + 64 * n * m,
        "determinantal_divisor": divisor,
        "gram": [[gram00, gram01], [gram01, gram11]],
        "base_family": family,
        "base_n": N,
        "base_z": base_z,
        "reserve_m": m,
        "four_square_deficit": deficit,
        "four_squares": list(squares),
        "reserve_gram": [[30 * m - reserve_shift, 0], [0, 30 * m + reserve_shift]],
        "columns": [
            {"vector": list(vector), "multiplicity": count}
            for vector, count in zip(vectors, counts)
            if count
        ],
        "checks": {
            "exact_column_count": True,
            "exact_zero_minor_count": True,
            "primitive_columns": True,
            "determinantal_divisor_one": True,
            "cauchy_binet": True,
            "parity_defect_identity": True,
            "finite_lower_bound": True,
            "constructive_upper_bound": True,
        },
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("n", type=int)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--zeros", type=int, help="Exact desired zero-minor count")
    group.add_argument("--density", type=Fraction, help="Choose z=floor(density*n^2), e.g. 5/36")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    z = args.zeros if args.zeros is not None else args.density.numerator * args.n * args.n // args.density.denominator
    report = make_witness(args.n, z)
    encoded = json.dumps(report, indent=2) + "\n"
    if args.output:
        args.output.write_text(encoded)
        print(f"Verified witness written to {args.output}")
    else:
        print(encoded, end="")


if __name__ == "__main__":
    main()

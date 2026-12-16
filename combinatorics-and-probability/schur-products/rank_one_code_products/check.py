#!/usr/bin/env python3
"""Verify and simulate full rank for independent binary tensor rows.

Run: python3 check.py --output checks.csv
The CSV includes Monte Carlo experiments at N=k*l and N=k*l+2, with exact small cases.
Columns with "reference" use a limiting constant and are not finite-size
predictions with a proved error bound. No third-party packages are needed.
"""
import argparse
import csv
import itertools
import math
import random
import sys
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

FIELDS = [
    "method", "k", "l", "rows", "u", "x_law", "seed", "trials", "all_x_nonzero",
    "full_rank", "full_rank_fraction", "wilson95_low", "wilson95_high", "exact_k2_square_probability",
    "exact_all_x_nonzero_probability", "asymptotic_full_rank_reference",
]
GAMMA = math.prod(1.0 - 2.0 ** -j for j in range(1, 60))
CASES = [(2, 4), (2, 12), (2, 32),
         (4, 4), (4, 12), (4, 32), (4, 64),
         (6, 6), (6, 12), (6, 32), (6, 64)]


def tensor(x, y, width):
    """Represent x tensor y as an integer with consecutive width-bit blocks."""
    row = 0
    while x:
        bit = x & -x
        row |= y << ((bit.bit_length() - 1) * width)
        x ^= bit
    return row


def has_full_rank(rows, dimension):
    """Regular GF(2) row elimination, allowing excess rows."""
    rank = 0
    pivots = [0] * dimension
    for row in rows:
        while row:
            p = row.bit_length() - 1
            if not pivots[p]:
                pivots[p] = row
                rank += 1
                if rank == dimension:
                    return True
                break
            row ^= pivots[p]
    return False


def direct_full_rank(rows, dimension):
    """Independent brute-force right-kernel test for exhaustive verification."""
    return all(any((row & z).bit_count() % 2 for row in rows)
               for z in range(1, 1 << dimension))


@lru_cache(maxsize=None)
def binary_square_exact(l, law):
    """Exact three-kernel formula for k=2 and N=2*l."""
    phi = [Fraction(1)]
    for j in range(1, l + 1):
        phi.append(phi[-1] * (1 - Fraction(1, 2**j)))
    numerator = Fraction(0)
    for a in range(l + 1):
        for b in range(l - a, l + 1):
            c = 2*l - a - b
            ways = math.comb(2*l, a) * math.comb(2*l - a, b)
            numerator += (ways * phi[l] * phi[a] * phi[b] * phi[c]
                          / (phi[l-a] * phi[l-b] * phi[l-c]))
    denominator = (3 if law == "nonzero" else 4) ** (2*l)
    return numerator / denominator


def result(method, k, l, u, law, seed, trials, eligible, full):
    d = k * l
    n = d + u
    p = full / trials
    z = 2.0 ** -k if law == "unrestricted" else 0.0
    survival = (1-z) ** n
    reference = 0.0
    for j in range(u + 1):
        mass = math.comb(n, j) * z**j * (1-z)**(n-j)
        phi = math.prod(1 - 2.0**-i for i in range(1, u-j+1))
        reference += mass * GAMMA / phi
    low = high = ""
    if method == "simulation":
        score = 1.959963984540054
        denom = 1 + score**2/trials
        center = (p + score**2/(2*trials)) / denom
        radius = score * math.sqrt(p*(1-p)/trials + score**2/(4*trials**2)) / denom
        low = "0" if full == 0 else f"{max(0, center-radius):.6g}"
        high = "1" if full == trials else f"{min(1, center+radius):.6g}"
    exact = ""
    if k == 2 and u == 0:
        value = binary_square_exact(l, law)
        if method == "exhaustive":
            assert value == Fraction(full, trials)
        exact = f"{float(value):.9g}"
    return [method, k, l, n, u, law, seed, trials, eligible, full,
            f"{p:.9g}", low, high, exact, f"{survival:.9g}", f"{reference:.9g}"]


def exhaustive(law):
    k = l = 2
    minimum = int(law == "nonzero")
    choices = [(x, tensor(x, y, l)) for x in range(minimum, 4) for y in range(4)]
    eligible = full = 0
    for sample in itertools.product(choices, repeat=4):
        rows = [row for x, row in sample]
        flag = has_full_rank(rows, 4)
        assert flag == direct_full_rank(rows, 4)
        eligible += all(x for x, row in sample)
        full += flag
    return result("exhaustive", k, l, 0, law, "", len(choices) ** 4, eligible, full)


def simulate(k, l, u, law, trials, seed):
    rng = random.Random(seed)
    d = k * l
    eligible = full = 0
    for _ in range(trials):
        if law == "nonzero":
            xs = [rng.randrange(1, 1 << k) for _ in range(d + u)]
        else:
            xs = [rng.getrandbits(k) for _ in range(d + u)]
        zeros = xs.count(0)
        eligible += int(zeros == 0)
        if zeros > u:
            continue  # Fewer than d nonzero rows remain.
        rows = (tensor(x, rng.getrandbits(l), l) for x in xs)
        full += has_full_rank(rows, d)
    return result("simulation", k, l, u, law, seed, trials, eligible, full)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trials", type=int, default=1200)
    parser.add_argument("--seed", type=int, default=20261128)
    parser.add_argument("--output", type=Path, default=Path("checks.csv"))
    args = parser.parse_args()
    if args.trials < 1:
        parser.error("--trials must be positive")
    with args.output.open("w", newline="", encoding="utf8") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(FIELDS)
        for law in ["unrestricted", "nonzero"]:
            writer.writerow(exhaustive(law))
        scenarios = [(k, l, 0) for k, l in CASES] + [(2, 12, 2), (4, 12, 2), (6, 12, 2)]
        for k, l, u in scenarios:
            for j, law in enumerate(["unrestricted", "nonzero"]):
                seed = args.seed + 100000 * k + 10 * l + j + 10000 * u
                writer.writerow(simulate(k, l, u, law, args.trials, seed))
                out.flush()
    print(f"Wrote {args.output}", file=sys.stderr)


if __name__ == "__main__":
    main()

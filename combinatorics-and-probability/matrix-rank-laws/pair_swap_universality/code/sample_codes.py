#!/usr/bin/env python3
"""Reproducible binary orthogonal and self-dual-code samplers.

All vectors and matrix rows are Python integers. Coordinate i is bit i; the
ambient dot product is parity of the bitwise intersection. No third-party
packages are used.

Mathematical sampling guarantees assume independent uniform random bits from
the supplied RNG. The default random.Random instance is seeded so examples are
reproducible. The code does not use simulation to justify the theorem.

UNIFORM ORTHOGONAL SAMPLER
--------------------------
The remaining subspace V always has a nondegenerate, nonalternating symmetric
bilinear form. Its characteristic vector c satisfies x.c = x.x for every x in
V. Select uniformly among norm-one vectors v, excluding c when dim(V)>1 is
odd. The complement v-perp is again nonalternating: its characteristic vector
is c+v, which vanishes precisely in the excluded case. The admissible vectors
are a single orthogonal-group orbit, and every one has the same number of
orthonormal completions. Recursion therefore gives a uniformly random ordered
orthonormal basis, equivalently a uniform element of O(dim(V),2).

With an arbitrary independent basis b_0,...,b_(m-1), uniform coefficient bits
sample V uniformly. If b_p.v=1, the vectors b_i+(b_i.v)b_p for i != p form an
independent basis of v-perp. This implements the recursion without enumerating
vectors or group elements. Rejection acceptance is at least 3/8 for m>=3;
the dimensions one and two have acceptance 1/2.

CODE ENSEMBLES
--------------
* graph_code: row span of [I | Q] for uniform Q in O(n,2).
* pair_randomized_graph_code: apply independent fair swaps to chosen matched
  pairs (i,n+i). Its closeness to uniform is the theorem proved in the paper.
* uniform_selfdual_code: let R be uniform in O(2n,2) and take the row span of
  R_i+R_(n+i). This distribution is exactly uniform on labelled binary
  self-dual codes, because O(2n,2) acts transitively on those codes. Equivalently,
  all self-dual codes contain the characteristic vector and correspond to
  Lagrangians in its symplectic quotient.

Rows returned by the latter two routines are bases, not necessarily canonical
representatives. Use reduced_row_echelon to compare the underlying subspaces.

Examples:
    python3 code/sample_codes.py --n 8 --samples 2 --seed 20261129
    python3 code/sample_codes.py --n 128 --ensemble paired --swap-count 32
    python3 code/sample_codes.py --self-test
"""

from __future__ import annotations

import argparse
import json
import random
from pathlib import Path
from typing import Iterable, Sequence


def dot(x: int, y: int) -> int:
    """Standard F_2 dot product of bit vectors."""
    return (x & y).bit_count() & 1


def linear_combination(basis: Sequence[int], coefficients: int) -> int:
    """XOR the basis vectors selected by the coefficient bits."""
    value = 0
    while coefficients:
        bit = coefficients & -coefficients
        value ^= basis[bit.bit_length() - 1]
        coefficients ^= bit
    return value


def reduced_row_echelon(rows: Iterable[int], width: int) -> tuple[int, ...]:
    """Unique RREF using increasing bit-coordinate order for the pivots."""
    work = list(rows)
    if width < 0 or any(x < 0 or x >> width for x in work):
        raise ValueError("row outside the stated ambient space")
    rank = 0
    for column in range(width):
        pivot = next((i for i in range(rank, len(work))
                      if (work[i] >> column) & 1), None)
        if pivot is None:
            continue
        work[rank], work[pivot] = work[pivot], work[rank]
        pivot_row = work[rank]
        for i in range(len(work)):
            if i != rank and ((work[i] >> column) & 1):
                work[i] ^= pivot_row
        rank += 1
        if rank == len(work):
            break
    return tuple(work[:rank])


def rank(rows: Iterable[int], width: int) -> int:
    return len(reduced_row_echelon(rows, width))


def is_orthogonal(rows: Sequence[int], n: int | None = None) -> bool:
    """Check Q Q^T=I and that Q is an n-by-n binary matrix."""
    if n is None:
        n = len(rows)
    if len(rows) != n or any(x < 0 or x >> n for x in rows):
        return False
    return all(dot(rows[i], rows[j]) == int(i == j)
               for i in range(n) for j in range(i + 1))


def is_selfdual(rows: Sequence[int], n: int) -> bool:
    """Check that the rows span a self-dual length-2n binary code."""
    if any(x < 0 or x >> (2 * n) for x in rows):
        return False
    return (rank(rows, 2 * n) == n and
            all(dot(rows[i], rows[j]) == 0
                for i in range(len(rows)) for j in range(i + 1)))


def sample_orthogonal(n: int, rng: random.Random) -> tuple[int, ...]:
    """Sample uniform O(n,2) from ideal unbiased rng.getrandbits calls.

    See the module docstring for the completion-count argument. This returns
    matrix rows; n=0 is supported as the unique empty orthogonal matrix.
    """
    if n < 0:
        raise ValueError("n must be nonnegative")
    basis = [1 << i for i in range(n)]
    characteristic = (1 << n) - 1
    output = []
    while basis:
        m = len(basis)
        while True:
            v = linear_combination(basis, rng.getrandbits(m))
            if not dot(v, v):
                continue
            if m > 1 and (m & 1) and v == characteristic:
                continue
            break
        output.append(v)
        pivot = next(i for i, b in enumerate(basis) if dot(b, v))
        pivot_vector = basis[pivot]
        basis = [b ^ pivot_vector if dot(b, v) else b
                 for i, b in enumerate(basis) if i != pivot]
        characteristic ^= v
    return tuple(output)


def graph_code(q: Sequence[int]) -> tuple[int, ...]:
    """Return the systematic generator [I | Q]."""
    n = len(q)
    if not is_orthogonal(q, n):
        raise ValueError("Q is not orthogonal")
    return tuple((1 << i) | (row << n) for i, row in enumerate(q))


def swap_pairs(rows: Sequence[int], n: int, swap_mask: int) -> tuple[int, ...]:
    """Swap coordinates i and n+i exactly when swap_mask has bit i set."""
    if swap_mask < 0 or swap_mask >> n:
        raise ValueError("swap mask must have at most n bits")
    low_mask = (1 << n) - 1
    output = []
    for row in rows:
        if row < 0 or row >> (2 * n):
            raise ValueError("row outside F_2^(2n)")
        left = row & low_mask
        right = row >> n
        difference = (left ^ right) & swap_mask
        output.append(row ^ difference ^ (difference << n))
    return tuple(output)


def pair_randomized_graph_code(n: int, rng: random.Random,
                               swap_count: int | None = None
                               ) -> tuple[int, ...]:
    """Uniform orthogonal graph code, with fair swaps in the first t pairs.

    The choice of the first t pairs is only a convention; any fixed t matched
    pairs have the same theorem. All pairs are used when swap_count is None.
    """
    t = n if swap_count is None else swap_count
    if not 0 <= t <= n:
        raise ValueError("swap_count must lie between zero and n")
    q = sample_orthogonal(n, rng)
    return swap_pairs(graph_code(q), n, rng.getrandbits(t))


def uniform_selfdual_code(n: int, rng: random.Random) -> tuple[int, ...]:
    """Exact uniform labelled self-dual-code comparator via O(2n,2)."""
    if n < 0:
        raise ValueError("n must be nonnegative")
    orthogonal = sample_orthogonal(2 * n, rng)
    return tuple(orthogonal[i] ^ orthogonal[n + i] for i in range(n))


def printable_rows(rows: Sequence[int], width: int) -> list[str]:
    """Print coordinate zero on the left, matching [I | Q] block notation."""
    return [format(row, f"0{width}b")[::-1] for row in rows]


def self_test(seed: int = 20261129) -> dict:
    """Structural checks, not a statistical substitute for uniformity proofs."""
    rng = random.Random(seed)
    dimensions = list(range(1, 21)) + [64, 128]
    records = []
    for n in dimensions:
        q = sample_orthogonal(n, rng)
        assert is_orthogonal(q, n), ("orthogonality", n)
        code = graph_code(q)
        assert is_selfdual(code, n), ("graph self-duality", n)
        mask = rng.getrandbits(n)
        paired = swap_pairs(code, n, mask)
        assert is_selfdual(paired, n), ("paired self-duality", n)
        assert swap_pairs(paired, n, mask) == code, ("swap involution", n)
        exact = uniform_selfdual_code(n, rng)
        assert is_selfdual(exact, n), ("exact comparator self-duality", n)
        # Every self-dual binary code contains the all-ones vector.
        assert rank([*exact, (1 << (2 * n)) - 1], 2 * n) == n
        partial = pair_randomized_graph_code(n, rng, min(n, 4))
        assert is_selfdual(partial, n), ("partial-swap self-duality", n)
        records.append({"n": n, "orthogonal": True,
                        "graph_selfdual": True, "paired_selfdual": True,
                        "uniform_comparator_selfdual": True,
                        "partial_swaps_selfdual": True})
    assert sample_orthogonal(0, rng) == ()
    return {"seed": seed, "checks_passed": True,
            "purpose": "Structural implementation checks; uniformity is proved mathematically.",
            "dimensions": records}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--n", type=int, default=8,
                        help="half the code length (default: 8)")
    parser.add_argument("--samples", type=int, default=1)
    parser.add_argument("--seed", type=int, default=20261129)
    parser.add_argument("--ensemble", choices=["all", "orthogonal", "graph", "paired", "uniform"],
                        default="all")
    parser.add_argument("--swap-count", type=int, default=None,
                        help="number of fixed matched pairs randomized; defaults to n")
    parser.add_argument("--self-test", action="store_true")
    parser.add_argument("--output", type=Path, default=None,
                        help="write the same JSON output to this path")
    args = parser.parse_args()
    if args.n < 1 or args.samples < 1:
        parser.error("--n and --samples must be positive")
    if args.swap_count is not None and not 0 <= args.swap_count <= args.n:
        parser.error("--swap-count must lie between zero and n")
    if args.self_test:
        result = self_test(args.seed)
    else:
        rng = random.Random(args.seed)
        results = []
        ensembles = ["orthogonal", "graph", "paired", "uniform"] if args.ensemble == "all" else [args.ensemble]
        for _ in range(args.samples):
            record = {}
            for name in ensembles:
                if name == "orthogonal":
                    rows = sample_orthogonal(args.n, rng)
                    assert is_orthogonal(rows)
                    record[name] = printable_rows(rows, args.n)
                elif name == "graph":
                    rows = graph_code(sample_orthogonal(args.n, rng))
                    assert is_selfdual(rows, args.n)
                    record[name] = printable_rows(rows, 2 * args.n)
                elif name == "paired":
                    rows = pair_randomized_graph_code(args.n, rng, args.swap_count)
                    assert is_selfdual(rows, args.n)
                    record[name] = printable_rows(reduced_row_echelon(rows, 2 * args.n), 2 * args.n)
                else:
                    rows = uniform_selfdual_code(args.n, rng)
                    assert is_selfdual(rows, args.n)
                    record[name] = printable_rows(reduced_row_echelon(rows, 2 * args.n), 2 * args.n)
            results.append(record)
        result = {"n": args.n, "code_length": 2 * args.n,
                  "seed": args.seed, "swap_count": args.n if args.swap_count is None else args.swap_count,
                  "coordinate_convention": "coordinate zero printed on the left",
                  "samples": results}
    encoded = json.dumps(result, indent=2) + "\n"
    if args.output is not None:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(encoded, encoding="utf-8")
    print(encoded, end="")


if __name__ == "__main__":
    main()

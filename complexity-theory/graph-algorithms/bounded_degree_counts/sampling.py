"""Exact ranking, unranking, and uniform sampling via self-reducibility.

Implements Section 8 of the manuscript: using the exact weighted counter as an
oracle, ranks and unranks all valid deletion sets of exact size k in
lexicographic order (represented as bit-strings in {0, 1}^n, where bit v = 1
iff v in S), and samples uniformly at random.
"""

from __future__ import annotations

import random
from typing import List, Optional, Sequence, Tuple

from branching import generate_leaves
from tensor_model import solve_via_leaves


def count_with_prefix(
    n: int,
    edges: Sequence[Tuple[int, int]],
    caps: Sequence[int],
    k: int,
    delta: int,
    prefix: Sequence[int],
) -> int:
    """Count exact size-k valid deletion sets extending prefix[0..t-1] in {0, 1}^t.

    Enforces prefix choices purely via unary vertex weights:
      prefix[v] == 1 -> weights[v] = (0, 1)
      prefix[v] == 0 -> weights[v] = (1, 0)
    """
    weights: List[Tuple[int, int]] = [(1, 1)] * n
    for v, bit in enumerate(prefix):
        weights[v] = (0, 1) if bit == 1 else (1, 0)
    leaves = generate_leaves(n, edges, caps, k, delta=delta, weights=weights)
    counts = solve_via_leaves(leaves, k)
    return counts[k]


def unrank_solution(
    n: int,
    edges: Sequence[Tuple[int, int]],
    caps: Sequence[int],
    k: int,
    delta: int,
    rank_idx: int,
) -> Tuple[int, ...]:
    """Return the rank_idx-th (0-indexed) valid size-k deletion set in lex order of {0,1}^n."""
    total = count_with_prefix(n, edges, caps, k, delta, [])
    if not (0 <= rank_idx < total):
        raise ValueError(f"rank_idx={rank_idx} out of range [0, {total}).")
    prefix: List[int] = []
    rem = rank_idx
    for _ in range(n):
        c0 = count_with_prefix(n, edges, caps, k, delta, prefix + [0])
        if rem < c0:
            prefix.append(0)
        else:
            rem -= c0
            prefix.append(1)
    return tuple(v for v, bit in enumerate(prefix) if bit == 1)


def rank_solution(
    n: int,
    edges: Sequence[Tuple[int, int]],
    caps: Sequence[int],
    k: int,
    delta: int,
    sol: Sequence[int],
) -> int:
    """Return the 0-indexed lexicographic rank of valid size-k deletion set sol."""
    sol_set = set(sol)
    bits = [1 if v in sol_set else 0 for v in range(n)]
    r = 0
    prefix: List[int] = []
    for bit in bits:
        if bit == 1:
            r += count_with_prefix(n, edges, caps, k, delta, prefix + [0])
        prefix.append(bit)
    return r


def sample_uniform(
    n: int,
    edges: Sequence[Tuple[int, int]],
    caps: Sequence[int],
    k: int,
    delta: int,
    rng: Optional[random.Random] = None,
) -> Optional[Tuple[int, ...]]:
    """Draw a single uniformly random valid size-k deletion set (or None if none exists)."""
    if rng is None:
        rng = random.SystemRandom()
    total = count_with_prefix(n, edges, caps, k, delta, [])
    if total == 0:
        return None
    idx = rng.randrange(total)
    return unrank_solution(n, edges, caps, k, delta, idx)

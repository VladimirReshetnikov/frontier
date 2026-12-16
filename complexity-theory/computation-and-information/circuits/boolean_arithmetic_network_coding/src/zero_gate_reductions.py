"""
Zero-gate bit-window reductions and algebraic identities for Boolean circuit
lower bounds on integer and finite-field arithmetic (Section 5 of the paper).

Verifies:
1. Exact zero-gate logical-shift reduction to integer multiplication X * 2^ell.
2. Exact zero-gate logical-shift reduction to integer squaring Z^2.
3. Exact zero-gate logical-shift reduction to integer quotient floor(A / B).
4. Exact zero-gate logical-shift reduction to integer remainder A mod B.
5. Exact zero-gate logical-shift reduction to integer floor square root floor(sqrt(A))
   with X placed at a fixed input-pin window independent of ell.
6. Exact zero-wraparound 2D shift reduction B(T) = 2^{ell_1} T^{ell_2} for
   multiplication in F_p[T] and F_{p^n} = F_p[T] / (P(T)) across arbitrary (p, n).
"""

from __future__ import annotations
import math
import random
from typing import Dict, List, Tuple


def verify_quotient_shift_reduction(m: int, trials: int = 200, seed: int = 42) -> Dict:
    """
    Verify that for A = X * 2^{2m} (X in {0,1}^m at fixed input bits [2m, 3m-1])
    and B = 2^{2m - ell} (0 <= ell < m), floor(A / B) == X * 2^ell identically,
    hitting m^2 distinct input-output terminal pairs (a_{2m+j}, q_{j+ell}).
    """
    rng = random.Random(seed)
    distinct_pairs = set()
    checked = 0
    for ell in range(m):
        B = 1 << (2 * m - ell)
        for j in range(m):
            distinct_pairs.add((2 * m + j, j + ell))
        sample_xs = [0, 1, (1 << m) - 1, ((1 << m) - 1) ^ 1]
        sample_xs += [rng.randrange(0, 1 << m) for _ in range(max(1, trials // m))]
        for X in sample_xs:
            A = X << (2 * m)
            Q = A // B
            assert Q == (X << ell), f"Quotient mismatch at m={m}, ell={ell}, X={X}"
            checked += 1
    assert len(distinct_pairs) == m * m
    return {
        "primitive": "integer_quotient",
        "m": m,
        "distinct_terminal_pairs": len(distinct_pairs),
        "instances_verified": checked,
        "passed": True,
    }


def verify_remainder_shift_reduction(r: int, trials: int = 200, seed: int = 43) -> Dict:
    """
    Verify that for m = 2r + 3, A = X * 2^m (X in {0,1}^r at fixed input bits [m, m+r-1]),
    and B = 2^m - 2^ell (0 <= ell < r), we have 0 <= X * 2^ell < B and
    A mod B == X * 2^ell identically, hitting r^2 distinct terminal pairs (a_{m+j}, rem_{j+ell}).
    """
    rng = random.Random(seed)
    m = 2 * r + 3
    distinct_pairs = set()
    checked = 0
    for ell in range(r):
        B = (1 << m) - (1 << ell)
        for j in range(r):
            distinct_pairs.add((m + j, j + ell))
        sample_xs = [0, 1, (1 << r) - 1, (1 << (r - 1))]
        sample_xs += [rng.randrange(0, 1 << r) for _ in range(max(1, trials // r))]
        for X in sample_xs:
            A = X << m
            rem = A % B
            expected = X << ell
            assert 0 <= expected < B
            assert rem == expected, f"Remainder mismatch at r={r}, ell={ell}, X={X}"
            checked += 1
    assert len(distinct_pairs) == r * r
    return {
        "primitive": "integer_remainder",
        "r": r,
        "m": m,
        "distinct_terminal_pairs": len(distinct_pairs),
        "instances_verified": checked,
        "passed": True,
    }


def verify_squaring_shift_reduction(k: int, trials: int = 200, seed: int = 44) -> Dict:
    """
    Verify that for m = 2k + 2 and Z = 2^{m + ell} + X (X in {0,1}^k at fixed bits [0, k-1],
    bit m + ell set to 1, 0 <= ell < k), bits [m + 1 .. m + 2k] of Z^2 equal X * 2^ell,
    hitting k^2 distinct input-output terminal pairs (z_j, sq_{m + 1 + j + ell}).
    """
    rng = random.Random(seed)
    m = 2 * k + 2
    distinct_pairs = set()
    checked = 0
    mask_2k = (1 << (2 * k)) - 1
    for ell in range(k):
        for j in range(k):
            distinct_pairs.add((j, m + 1 + j + ell))
        sample_xs = [0, 1, (1 << k) - 1, (1 << (k - 1)) + 1]
        sample_xs += [rng.randrange(0, 1 << k) for _ in range(max(1, trials // k))]
        for X in sample_xs:
            # Verify disjoint bit supports of 2^{m+ell} and X:
            assert (X & (1 << (m + ell))) == 0
            Z = (1 << (m + ell)) | X
            sq = Z * Z
            extracted = (sq >> (m + 1)) & mask_2k
            assert extracted == (X << ell), f"Squaring mismatch at k={k}, ell={ell}, X={X}"
            checked += 1
    assert len(distinct_pairs) == k * k
    return {
        "primitive": "integer_squaring",
        "k": k,
        "total_input_bits": m + k,
        "distinct_terminal_pairs": len(distinct_pairs),
        "instances_verified": checked,
        "passed": True,
    }


def verify_isqrt_shift_reduction(k: int, trials: int = 300, seed: int = 45) -> Dict:
    """
    Verify Theorem 5.4 (Zero-Gate Fixed-Window Floor-Square-Root Shift Identity):
    For k >= 1, set:
        p = 4k + 20,
        M = 14k + 90,
        x_lo = M + p + 3 = 18k + 113.
    For any shift 0 <= ell < k, define U_ell = 2^M - 2^{M - p + ell}.
    Then:
      (a) U_ell^2, X * 2^{x_lo} (for 0 <= X < 2^k), and U_ell occupy pairwise
          disjoint binary bit intervals in [0, 28k + 180]:
            - supp(U_ell) subset [0, M - 1] = [0, 14k + 89],
            - supp(X * 2^{x_lo}) subset [18k + 113, 19k + 112],
            - supp(U_ell^2) subset [2(M - p + ell), 2M] subset [20k + 140, 28k + 180].
      (b) For A_ell(X) = U_ell^2 + X * 2^{x_lo} + U_ell,
            floor(sqrt(A_ell(X))) = U_ell + X * 2^{p + 2} + X * 2^{2 + ell}.
      (c) Bits [2 .. 2 + 2k - 1] of floor(sqrt(A_ell(X))) equal X * 2^ell identically,
          routing fixed input pin a_{x_lo + j} to output pin s_{2 + j + ell} across
          all k^2 distinct pairs (j, ell) in [k]^2 with zero Boolean gates.
    """
    rng = random.Random(seed)
    p = 4 * k + 20
    M = 14 * k + 90
    x_lo = M + p + 3
    x_hi = x_lo + k - 1
    mask_2k = (1 << (2 * k)) - 1

    distinct_pairs = set()
    checked = 0
    for ell in range(k):
        U = (1 << M) - (1 << (M - p + ell))
        U2 = U * U
        # Check strict bit-window disjointness
        assert U < (1 << M) and M - 1 < x_lo
        assert (U2 & ((1 << (x_hi + 1)) - 1)) == 0
        for j in range(k):
            distinct_pairs.add((x_lo + j, 2 + j + ell))

        sample_xs = [0, 1, 2, (1 << k) - 1, (1 << (k - 1)), (1 << k) - 2]
        sample_xs += [rng.randrange(0, 1 << k) for _ in range(max(1, trials // k))]
        for X in sample_xs:
            X_shifted = X << x_lo
            # Bitwise OR equals integer sum because supports are disjoint!
            assert (U2 & X_shifted) == 0 and (U2 & U) == 0 and (X_shifted & U) == 0
            A = U2 | X_shifted | U
            s = math.isqrt(A)
            W = (X << (p + 2)) + (X << (2 + ell))
            assert s == U + W, f"Full isqrt identity failed at k={k}, ell={ell}, X={X}"
            # Note U = 2^M - 2^{M - p + ell} has 0s in bits [0 .. M - p + ell - 1],
            # and M - p + ell >= 10k + 70 > 2 + 2k, while X * 2^{p+2} starts at bit 4k + 22 > 2 + 2k!
            extracted = (s >> 2) & mask_2k
            assert extracted == (X << ell), f"Bit extraction failed at k={k}, ell={ell}, X={X}"
            checked += 1

    assert len(distinct_pairs) == k * k
    return {
        "primitive": "integer_floor_sqrt",
        "k": k,
        "operand_bits_n": 2 * M + 1,
        "x_window": [x_lo, x_hi],
        "distinct_terminal_pairs": len(distinct_pairs),
        "instances_verified": checked,
        "passed": True,
    }


def poly_mul_mod_f_pn(a: List[int], b: List[int], p: int, mod_poly: List[int]) -> List[int]:
    """Multiply two polynomials modulo (p, mod_poly) where mod_poly is monic of degree n."""
    n = len(mod_poly) - 1
    assert mod_poly[-1] == 1
    prod = [0] * (2 * n - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                prod[i + j] = (prod[i + j] + ai * bj) % p
    for deg in range(2 * n - 2, n - 1, -1):
        coeff = prod[deg]
        if coeff:
            shift = deg - n
            for k in range(n + 1):
                prod[shift + k] = (prod[shift + k] - coeff * mod_poly[k]) % p
    return prod[:n]


def verify_finite_field_2d_shift(p: int, n: int, mod_poly: List[int], trials: int = 120, seed: int = 46) -> Dict:
    """
    Verify Theorem 5.5 (2D Zero-Wraparound Shift in F_{p^n}):
    For prime p >= 2 and extension degree n >= 2 (or n = 1 when b >= 4),
    B(T) = 2^{ell_1} T^{ell_2} routes m_0 * k_0 = Theta(n * ceil(log2 p)) input bits
    across m_0 * k_0 distinct shifts without mod-p or mod-P(T) wraparound.
    """
    rng = random.Random(seed)
    b = (p - 1).bit_length()  # ceil(log2 p) for prime p >= 2; for p=2, b=1
    if p == 2:
        b = 1
        k0 = 1
    else:
        b = math.ceil(math.log2(p))
        k0 = max(1, (b - 1) // 2)
    m0 = max(1, n // 2)

    # Verify max shifted coefficient < p and max shifted degree < n (when n >= 2)
    if p > 2 and k0 >= 1:
        assert ((1 << k0) - 1) * (1 << (k0 - 1)) < p
    if n >= 2:
        assert (m0 - 1) + (m0 - 1) < n

    distinct_pairs = set()
    checked = 0
    for ell1 in range(k0):
        for ell2 in range(m0):
            if n == 1 and ell2 > 0:
                continue
            B = [0] * n
            B[ell2] = (1 << ell1) % p
            for i in range(m0):
                for r_bit in range(k0):
                    distinct_pairs.add(((i, r_bit), (i + ell2, r_bit + ell1)))
            for _ in range(max(1, trials // max(1, k0 * m0))):
                A = [0] * n
                bits = [[rng.randrange(0, 2) for _ in range(k0)] for _ in range(m0)]
                for i in range(m0):
                    val = sum(bits[i][r_bit] << r_bit for r_bit in range(k0))
                    A[i] = val
                C = poly_mul_mod_f_pn(A, B, p, mod_poly)
                for i in range(m0):
                    out_coeff = C[i + ell2]
                    for r_bit in range(k0):
                        got_bit = (out_coeff >> (r_bit + ell1)) & 1
                        assert got_bit == bits[i][r_bit], (
                            f"2D F_p^n shift mismatch at p={p}, n={n}, ell=({ell1},{ell2})"
                        )
                checked += 1

    return {
        "primitive": f"F_({p}^{n})_multiplication",
        "p": p,
        "n": n,
        "b": b,
        "active_bits_routed": m0 * k0,
        "distinct_terminal_pairs": len(distinct_pairs),
        "instances_verified": checked,
        "passed": True,
    }

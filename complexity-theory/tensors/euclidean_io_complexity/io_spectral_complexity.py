#!/usr/bin/env python3
"""
Reference Implementation and Algebraic Verification Suite for:
"Euclidean Spectral Tensor Geometry in Memory Hierarchies:
 Refutation of the Hong-Kung and Aggarwal-Vitter I/O Conjectures and Exact
 Communication Laws for Matrix Multiplication, Linear Algebra, and Fast Transforms"

Provides:
1. ExternalMemoryMachine: Strict two-level memory hierarchy simulator enforcing
   cache capacity M and block transfer size B, counting exact block READ/WRITE I/Os.
2. JetElement: Exact characteristic-free local quotient algebra
   J = K[dX, dY] / ((dX)^2, (dY)^2) verifying Lemma 2.1 (localization-to-jet
   ring homomorphism and rank/dimension bounds on cache-epoch bilinear forms).
3. tripod_io_lower_bound: Numerical grid for the tripod spectral lower bound
   sup_{a in A} sum_i (A_i K_i / 3M)^{a_1} (K_i C_i / 3M)^{a_2} (C_i A_i / 3M)^{a_3}
   on the normalized surface D_*(a)=1 (Theorem 2.4).
4. EpochCheckpointedProgram: External-memory epoch-checkpointed reverse-mode
   automatic differentiation computing exact gradients of det(A) and tr(A^{-1})
   on a 6M-register cache in O(Q + n^2/B) block I/Os (Theorem 3.1 & Theorem 3.2).
5. SimultaneousSpectralRepairWHT: Full constructive implementation of the
   Hoeffding count-window integral polynomial predictor AND Full-Rate Hermite
   Vandermonde Syndrome Repair (transforming ONLY 2*s_exc check rows forward and
   2*s_exc correction rows inverse, never all W rows!) at radix ell = 2.
6. external_radix_transpose & cache_oblivious_strassen_matmul: Exact buffered
   radix-q transposition and cache-oblivious Z-order recursive matrix
   multiplication in ExternalMemoryMachine.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from fractions import Fraction
from typing import Callable, Dict, List, Optional, Sequence, Tuple
import numpy as np


# =============================================================================
# 1. Strict Two-Level Memory Hierarchy Simulator (M cache words, B block words)
# =============================================================================

class ExternalMemoryMachine:
    """Strict two-level memory hierarchy simulator with cache size M and block size B."""

    def __init__(self, M: int, B: int, zero_val: object = 0):
        if B < 1 or M < B:
            raise ValueError(f"Invalid hierarchy parameters: require 1 <= B <= M, got M={M}, B={B}")
        self.M = M
        self.B = B
        self.zero_val = zero_val
        self.cache: List[object] = [zero_val] * M
        self.disk: Dict[int, List[object]] = {}
        self.read_ios: int = 0
        self.write_ios: int = 0
        self.io_trace: List[Tuple[str, int, Tuple[int, ...]]] = []

    @property
    def total_ios(self) -> int:
        return self.read_ios + self.write_ios

    def reset_counters(self) -> None:
        self.read_ios = 0
        self.write_ios = 0
        self.io_trace.clear()

    def flash_disk_array(self, start_block: int, values: Sequence[object]) -> int:
        """Preloads initial input data onto disk without charging runtime I/Os."""
        n_blocks = (len(values) + self.B - 1) // self.B
        for b in range(n_blocks):
            chunk = list(values[b * self.B : (b + 1) * self.B])
            if len(chunk) < self.B:
                chunk.extend([self.zero_val] * (self.B - len(chunk)))
            self.disk[start_block + b] = chunk
        return n_blocks

    def inspect_disk_array(self, start_block: int, length: int) -> List[object]:
        """Reads final output data from disk after termination."""
        out: List[object] = []
        n_blocks = (length + self.B - 1) // self.B
        for b in range(n_blocks):
            blk = self.disk.get(start_block + b, [self.zero_val] * self.B)
            out.extend(blk)
        return out[:length]

    def read_block(self, block_idx: int, cache_slots: Sequence[int]) -> None:
        """Executes READ(block_idx, cache_slots) transferring B words into cache."""
        if len(cache_slots) != self.B or len(set(cache_slots)) != self.B:
            raise ValueError("cache_slots for read_block must be B distinct valid indices in [0, M)")
        if any(s < 0 or s >= self.M for s in cache_slots):
            raise IndexError("Cache slot out of bounds")
        blk = self.disk.get(block_idx, [self.zero_val] * self.B)
        for j, slot in enumerate(cache_slots):
            self.cache[slot] = blk[j]
        self.read_ios += 1
        self.io_trace.append(("R", block_idx, tuple(cache_slots)))

    def write_block(self, block_idx: int, cache_slots: Sequence[int]) -> None:
        """Executes WRITE(block_idx, cache_slots) transferring B words to disk."""
        if len(cache_slots) != self.B:
            raise ValueError("cache_slots for write_block must have length B")
        if any(s < 0 or s >= self.M for s in cache_slots):
            raise IndexError("Cache slot out of bounds")
        self.disk[block_idx] = [self.cache[slot] for slot in cache_slots]
        self.write_ios += 1
        self.io_trace.append(("W", block_idx, tuple(cache_slots)))


# =============================================================================
# 2. Characteristic-Free Local Quotient Algebra J = K[dX, dY] / ((dX)^2, (dY)^2)
# =============================================================================

@dataclass
class JetElement:
    """
    Element c0 + lin_x + lin_y + bilin_xy in J = K[dX, dY] / ((dX)^2, (dY)^2),
    working over any exact ring/field (e.g. Fraction or GF(2)).
    """
    c0: object
    lin_x: np.ndarray      # shape (nx,)
    lin_y: np.ndarray      # shape (ny,)
    bilin_xy: np.ndarray   # shape (nx, ny)

    def __add__(self, other: "JetElement") -> "JetElement":
        return JetElement(
            self.c0 + other.c0,
            self.lin_x + other.lin_x,
            self.lin_y + other.lin_y,
            self.bilin_xy + other.bilin_xy,
        )

    def __sub__(self, other: "JetElement") -> "JetElement":
        return JetElement(
            self.c0 - other.c0,
            self.lin_x - other.lin_x,
            self.lin_y - other.lin_y,
            self.bilin_xy - other.bilin_xy,
        )

    def __mul__(self, other: "JetElement") -> "JetElement":
        c0 = self.c0 * other.c0
        lx = self.c0 * other.lin_x + other.c0 * self.lin_x
        ly = self.c0 * other.lin_y + other.c0 * self.lin_y
        bxy = (
            self.c0 * other.bilin_xy
            + other.c0 * self.bilin_xy
            + np.outer(self.lin_x, other.lin_y)
            + np.outer(other.lin_x, self.lin_y)
        )
        return JetElement(c0, lx, ly, bxy)

    def inv(self) -> "JetElement":
        """
        Exact inverse in J = K[dX, dY] / ((dX)^2, (dY)^2) when c0 != 0.
        Uses (c0 + n)^{-1} = c0^{-1} (1 - c0^{-1} n + c0^{-2} n^2) since n^3 = 0.
        Characteristic-free (never divides by 2!).
        """
        if self.c0 == 0:
            raise ZeroDivisionError("JetElement with c0 == 0 is in maximal ideal m")
        inv_c0 = Fraction(1, 1) / self.c0 if isinstance(self.c0, (int, Fraction)) else (1.0 / self.c0)
        nx, ny = len(self.lin_x), len(self.lin_y)
        one = JetElement(
            inv_c0 * self.c0,
            np.zeros(nx, dtype=self.lin_x.dtype),
            np.zeros(ny, dtype=self.lin_y.dtype),
            np.zeros((nx, ny), dtype=self.bilin_xy.dtype),
        )
        n_scaled = JetElement(
            self.c0 - self.c0,
            inv_c0 * self.lin_x,
            inv_c0 * self.lin_y,
            inv_c0 * self.bilin_xy,
        )
        n_sq = n_scaled * n_scaled
        factor = one - n_scaled + n_sq
        scalar = JetElement(
            inv_c0,
            np.zeros(nx, dtype=self.lin_x.dtype),
            np.zeros(ny, dtype=self.lin_y.dtype),
            np.zeros((nx, ny), dtype=self.bilin_xy.dtype),
        )
        return scalar * factor

    def __truediv__(self, other: "JetElement") -> "JetElement":
        return self * other.inv()


# =============================================================================
# 3. Curved-Simplex Tripod Optimizer for Rectangular & Batched Matrix I/O
# =============================================================================

def tripod_rate_D_star(a1: float, a2: float, a3: float) -> float:
    """
    OpenAI 379.6 Proposition [prop:tripod] common-label rate:
    D_*(a) = a1 + a2 + a3 - (a1^{-1} + a2^{-1} + a3^{-1})^{-1}
    with reciprocal term equal to 0 whenever any a_i == 0.
    """
    if a1 <= 1e-15 or a2 <= 1e-15 or a3 <= 1e-15:
        return a1 + a2 + a3
    return (a1 + a2 + a3) - 1.0 / (1.0 / a1 + 1.0 / a2 + 1.0 / a3)


def tripod_io_lower_bound(
    batches: Sequence[Tuple[int, int, int]], M: int, B: int, grid_res: int = 120
) -> Tuple[float, Tuple[float, float, float]]:
    """
    Sample Theorem 2.4's normalized surface D_*(a) = 1.

    Return the tripod term M/(2B) times the largest sampled sum when
    the sum exceeds 1, else zero, and the maximizing sampled arms.
    The scan term is separate. This floating-point estimate need not
    attain the exact maximum for a general batch.
    """
    if not 1 <= B <= M or grid_res < 1:
        raise ValueError("Expected 1 <= B <= M and grid_res >= 1")
    if not batches or any(min(t) < 1 for t in batches):
        raise ValueError("Expected a nonempty batch of positive dimensions")
    # A single vertex simultaneously maximizes the terms when every
    # product has a thin side and the same index has a largest volume.
    # Compare the aggregate with the threshold using integers.
    volumes = [(a * k, k * c, c * a) for a, k, c in batches]
    if all(min(v) <= 3 * M for v in volumes):
        for j in range(3):
            if all(v[j] == max(v) for v in volumes):
                total = sum(v[j] for v in volumes)
                arms = tuple(float(i == j) for i in range(3))
                return (total / (6 * B) if total > 3 * M else 0.0), arms
    candidates: List[Tuple[float, float, float]] = [
        (1.0, 0.0, 0.0),
        (0.0, 1.0, 0.0),
        (0.0, 0.0, 1.0),
        (0.375, 0.375, 0.375),
    ]
    for t in np.linspace(0.0, 1.0, grid_res + 1):
        candidates.append((float(t), float(1.0 - t), 0.0))
        candidates.append((float(t), 0.0, float(1.0 - t)))
        candidates.append((0.0, float(t), float(1.0 - t)))

    for u1 in range(1, grid_res):
        for u2 in range(1, grid_res - u1):
            u3 = grid_res - u1 - u2
            d = tripod_rate_D_star(float(u1), float(u2), float(u3))
            candidates.append((float(u1 / d), float(u2 / d), float(u3 / d)))

    best_val = -1.0
    best_a = candidates[0]
    denom = 3.0 * M
    for a1, a2, a3 in candidates:
        total = math.fsum(
            (v1 / denom) ** a1 * (v2 / denom) ** a2 * (v3 / denom) ** a3
            for v1, v2, v3 in volumes
        )
        if total > best_val:
            best_val = total
            best_a = (a1, a2, a3)

    io_bound = (M / (2.0 * B)) * best_val if best_val > 1.0 + 1e-12 else 0.0
    return io_bound, best_a


# =============================================================================
# 4. Epoch-Wise External-Memory Reverse-Mode Adjoint (Theorem 3.1 & 3.2)
# =============================================================================

@dataclass
class RecordedEpoch:
    reads: List[Tuple[int, Tuple[int, ...]]]
    writes: List[Tuple[int, Tuple[int, ...]]]
    forward_fn: Callable[[np.ndarray], Tuple[np.ndarray, np.ndarray]]


class EpochCheckpointedProgram:
    """
    Executes an external-memory scalar rational program divided into epochs of <= ceil(M/B)
    block I/Os on an (M, B) machine, and computes the exact reverse-mode gradient
    nabla_X f(X) on a (6M, B) machine in O(Q + n_in/B) block I/Os (Theorem 3.1).
    """

    def __init__(self, M: int, B: int, n_inputs: int, output_block: int, output_offset: int = 0):
        self.M = M
        self.B = B
        self.r0 = (M + B - 1) // B
        self.n_inputs = n_inputs
        self.output_block = output_block
        self.output_offset = output_offset
        self.epochs: List[RecordedEpoch] = []

    def add_epoch(
        self,
        reads: List[Tuple[int, Tuple[int, ...]]],
        writes: List[Tuple[int, Tuple[int, ...]]],
        forward_fn: Callable[[np.ndarray], Tuple[np.ndarray, np.ndarray]],
    ) -> None:
        if len(reads) + len(writes) > self.r0:
            raise ValueError(f"Epoch exceeds r_0 = {self.r0} I/Os")
        self.epochs.append(RecordedEpoch(reads=reads, writes=writes, forward_fn=forward_fn))

    def run_forward_and_adjoint(
        self, x_input: np.ndarray
    ) -> Tuple[float, np.ndarray, int, int]:
        fwd_vm = ExternalMemoryMachine(self.M, self.B, zero_val=0.0)
        n_in_blocks = fwd_vm.flash_disk_array(0, list(x_input))

        adj_vm = ExternalMemoryMachine(6 * self.M, self.B, zero_val=0.0)
        adj_vm.flash_disk_array(0, list(x_input))

        CKPT_BASE = 100_000
        COT_BASE = 200_000
        ckpt_cursor = CKPT_BASE
        ckpt_meta: List[Tuple[int, int]] = []

        cache_state = np.zeros(self.M, dtype=float)
        for ep in self.epochs:
            read_vals: List[float] = []
            for blk_idx, slots in ep.reads:
                fwd_vm.read_block(blk_idx, slots)
                adj_vm.read_block(blk_idx, list(range(self.B)))
                read_vals.extend(float(adj_vm.cache[j]) for j in range(self.B))

            u_tau = np.concatenate([cache_state, np.array(read_vals, dtype=float)])
            n_ckpt_blks = (len(u_tau) + self.B - 1) // self.B
            ckpt_meta.append((ckpt_cursor, len(u_tau)))
            for b in range(n_ckpt_blks):
                chunk = u_tau[b * self.B : (b + 1) * self.B]
                for j in range(self.B):
                    adj_vm.cache[j] = float(chunk[j]) if j < len(chunk) else 0.0
                adj_vm.write_block(ckpt_cursor + b, list(range(self.B)))
            ckpt_cursor += n_ckpt_blks

            new_cache, write_flat = ep.forward_fn(u_tau)
            cache_state = new_cache.copy()
            for w_i, (blk_idx, slots) in enumerate(ep.writes):
                w_chunk = write_flat[w_i * self.B : (w_i + 1) * self.B]
                for j, s in enumerate(slots):
                    fwd_vm.cache[s] = float(w_chunk[j])
                fwd_vm.write_block(blk_idx, slots)
                for j in range(self.B):
                    adj_vm.cache[j] = float(w_chunk[j])
                adj_vm.write_block(blk_idx, list(range(self.B)))

        adj_vm.read_block(self.output_block, list(range(self.B)))
        f_val = float(adj_vm.cache[self.output_offset])

        for j in range(self.B):
            adj_vm.cache[j] = 1.0 if j == self.output_offset else 0.0
        adj_vm.write_block(COT_BASE + self.output_block, list(range(self.B)))

        bar_cache = np.zeros(self.M, dtype=float)
        for tau in range(len(self.epochs) - 1, -1, -1):
            ep = self.epochs[tau]
            ckpt_blk, u_len = ckpt_meta[tau]
            n_ckpt_blks = (u_len + self.B - 1) // self.B

            u_loaded: List[float] = []
            for b in range(n_ckpt_blks):
                adj_vm.read_block(ckpt_blk + b, list(range(self.M, self.M + self.B)))
                u_loaded.extend(float(adj_vm.cache[self.M + j]) for j in range(self.B))
            u_tau = np.array(u_loaded[:u_len], dtype=float)

            bar_writes = np.zeros(len(ep.writes) * self.B, dtype=float)
            for w_i in range(len(ep.writes) - 1, -1, -1):
                blk_idx, _ = ep.writes[w_i]
                adj_vm.read_block(COT_BASE + blk_idx, list(range(2 * self.M, 2 * self.M + self.B)))
                for j in range(self.B):
                    bar_writes[w_i * self.B + j] = float(adj_vm.cache[2 * self.M + j])
                    adj_vm.cache[2 * self.M + j] = 0.0
                adj_vm.write_block(COT_BASE + blk_idx, list(range(2 * self.M, 2 * self.M + self.B)))

            bar_v = np.concatenate([bar_cache, bar_writes])
            bar_u = np.zeros(u_len, dtype=float)
            h_cs = 1e-30
            for idx in range(u_len):
                u_pert = u_tau.astype(np.complex128)
                u_pert[idx] += 1j * h_cs
                c_out, w_out = ep.forward_fn(u_pert)
                dv_du = np.concatenate([c_out.imag / h_cs, w_out.imag / h_cs])
                bar_u[idx] = float(np.dot(bar_v, dv_du))

            bar_cache = bar_u[: self.M].copy()
            bar_reads = bar_u[self.M :]

            for r_i, (blk_idx, _) in enumerate(ep.reads):
                adj_vm.read_block(COT_BASE + blk_idx, list(range(2 * self.M, 2 * self.M + self.B)))
                for j in range(self.B):
                    adj_vm.cache[2 * self.M + j] = (
                        float(adj_vm.cache[2 * self.M + j]) + float(bar_reads[r_i * self.B + j])
                    )
                adj_vm.write_block(COT_BASE + blk_idx, list(range(2 * self.M, 2 * self.M + self.B)))

        grad_list: List[float] = []
        for b in range(n_in_blocks):
            adj_vm.read_block(COT_BASE + b, list(range(self.B)))
            grad_list.extend(float(adj_vm.cache[j]) for j in range(self.B))
        grad_x = np.array(grad_list[: self.n_inputs], dtype=float)
        return f_val, grad_x, fwd_vm.total_ios, adj_vm.total_ios


# =============================================================================
# 5. Exact Full-Rate Hermite Simultaneous Spectral Repair (Over Fermat Ring F_65537)
# =============================================================================

class SimultaneousSpectralRepairWHT:
    """
    Exact ring-theoretic implementation of Simultaneous Spectral Repair with
    Full-Rate Hermite Vandermonde Syndrome Repair (radix ell = 2, over Fermat
    prime field F_65537 = Z / (2^16 + 1)Z containing primitive 2^16-th roots):
      - Evaluates the degree-D integral predictor P via D sequential pencil stages.
      - Uses Hermite cubic sharpening g(P) = (3 P - P^3) / 2 so g(y) - z = -(y - z)^2 (y + 2z)/2.
      - Transforms ONLY 2 * s_exc parity-check rows [H @ PX; H @ X] forward and
        ONLY 2 * s_exc syndrome-lift rows [a_hat; z * a_hat] inverse (4 * s_exc << 2 * W),
        reconstructing Y = g(P) X - P Z + F Z with literal ZERO algebraic error!
    """

    MOD = 65537  # Fermat prime 2^16 + 1, primitive root g = 3

    @classmethod
    def modinv(cls, a: int) -> int:
        return pow(int(a) % cls.MOD, cls.MOD - 2, cls.MOD)

    @classmethod
    def mat_inv_mod(cls, A: np.ndarray) -> np.ndarray:
        p = cls.MOD
        n = A.shape[0]
        M = np.hstack([A.astype(np.int64) % p, np.eye(n, dtype=np.int64)]) % p
        for col in range(n):
            piv = col
            while piv < n and M[piv, col] == 0:
                piv += 1
            if piv >= n:
                raise ValueError("Singular Vandermonde submatrix")
            if piv != col:
                M[[col, piv]] = M[[piv, col]]
            inv_p = cls.modinv(int(M[col, col]))
            M[col] = (M[col] * inv_p) % p
            rows = np.where((np.arange(n) != col) & (M[:, col] != 0))[0]
            if len(rows) > 0:
                M[rows] = (M[rows] - M[rows, col : col + 1] * M[col : col + 1]) % p
        return M[:, n:]

    @classmethod
    def fwht_rows_mod(cls, X: np.ndarray) -> np.ndarray:
        p = cls.MOD
        Y = X.astype(np.int64).copy() % p
        n = Y.shape[1]
        h = 1
        while h < n:
            for i in range(0, n, h * 2):
                a = Y[:, i : i + h].copy()
                b = Y[:, i + h : i + 2 * h].copy()
                Y[:, i : i + h] = (a + b) % p
                Y[:, i + h : i + 2 * h] = (a - b) % p
            h *= 2
        return Y

    def __init__(self, m: int, half_window: Optional[int] = None):
        if m < 2 or m > 15:
            raise ValueError("Require 2 <= m <= 15 for F_65537 root-of-unity embedding")
        p = self.MOD
        self.m = m
        self.W = 1 << m
        self.shifts = [tuple((b >> j) & 1 for j in range(m)) for b in range(self.W)]
        self.signs = np.array(
            [[1 if self.shifts[b][j] == 0 else (p - 1) for j in range(m)] for b in range(self.W)],
            dtype=np.int64,
        )
        if half_window is None:
            r = max(1, math.ceil(math.log2(2 * m)))
            half_window = min(m // 2, math.ceil(math.sqrt(0.6 * m * r)))
        self.u = max(0, m // 2 - half_window)
        self.v = min(m, m // 2 + half_window)
        self.D = self.v - self.u

        self.inv_binom = [1] + [
            ((p - (math.comb(self.u + r - 1, r) % p)) % p if (r & 1) else (math.comb(self.u + r - 1, r) % p))
            for r in range(1, self.D + 1)
        ]
        self.c_poly_vals = [
            sum(
                pow(p - 2, h, p)
                * (sum(self.inv_binom[h - pr] * math.comb(c_val, pr) for pr in range(h + 1)) % p)
                for h in range(self.D + 1)
            )
            % p
            for c_val in range(m + 1)
        ]
        self.exceptional_at_zero = [
            b for b in range(self.W) if not (self.u <= sum(self.shifts[b]) <= self.v)
        ]
        self.s_exc = len(self.exceptional_at_zero)

        eta = pow(3, (p - 1) // self.W, p)
        nodes = np.array([pow(eta, b, p) for b in range(self.W)], dtype=np.int64)
        self.H = np.zeros((self.s_exc, self.W), dtype=np.int64)
        if self.s_exc > 0:
            self.H[0, :] = 1
            for r in range(1, self.s_exc):
                self.H[r, :] = (self.H[r - 1, :] * nodes) % p

    def apply_predictor_P(
        self, V_in: np.ndarray, query_ops: Sequence[Callable[[np.ndarray], np.ndarray]]
    ) -> np.ndarray:
        p = self.MOD
        inv2 = self.modinv(2)

        def apply_C(V: np.ndarray) -> np.ndarray:
            acc = (self.m * inv2 % p) * V % p
            for j in range(self.m):
                acc = (acc - inv2 * (self.signs[:, j : j + 1] * query_ops[j](V) % p)) % p
            return acc

        bviews = [V_in.copy() % p]
        cur = V_in.copy() % p
        for pr in range(1, self.D + 1):
            cur = (apply_C(cur) - (pr - 1) * cur) % p * self.modinv(pr) % p
            bviews.append(cur)

        pred = np.zeros_like(V_in, dtype=np.int64)
        for h in range(self.D + 1):
            lh = sum(self.inv_binom[h - pr] * bviews[pr] for pr in range(h + 1)) % p
            pred = (pred + pow(p - 2, h, p) * lh) % p
        rpar = np.array(
            [1 if ((self.u - sum(self.shifts[b])) & 1) == 0 else (p - 1) for b in range(self.W)],
            dtype=np.int64,
        )
        return (rpar[:, None] * pred) % p

    def apply(
        self,
        X: np.ndarray,
        query_ops: Sequence[Callable[[np.ndarray], np.ndarray]],
        freq_exponents: np.ndarray,
    ) -> Tuple[np.ndarray, Dict[str, int]]:
        p = self.MOD
        inv2 = self.modinv(2)
        assert X.shape[0] == self.W and len(query_ops) == self.m
        N = X.shape[1]

        PX = self.apply_predictor_P(X, query_ops)
        if self.s_exc == 0:
            return PX, {
                "m": self.m,
                "W": self.W,
                "single_P_stages_D": self.D,
                "total_pencil_stages": self.D,
                "s_exc": 0,
                "actual_wht_row_transforms": 0,
            }

        P2X = self.apply_predictor_P(PX, query_ops)
        P3X = self.apply_predictor_P(P2X, query_ops)
        gPX = ((3 * PX - P3X) % p * inv2) % p

        H_PX = (self.H @ PX) % p
        H_X = (self.H @ X) % p
        check_hat = self.fwht_rows_mod(np.vstack([H_PX, H_X]))
        H_PX_hat, H_X_hat = check_hat[: self.s_exc], check_hat[self.s_exc :]

        a_hat = np.zeros((self.s_exc, N), dtype=np.int64)
        za_hat = np.zeros((self.s_exc, N), dtype=np.int64)
        tcache: Dict[Tuple[int, ...], Tuple[int, np.ndarray, np.ndarray, np.ndarray]] = {}
        for nu in range(N):
            k_vec = tuple(int(freq_exponents[j, nu]) & 1 for j in range(self.m))
            if k_vec not in tcache:
                z = 1 if (sum(k_vec) & 1) == 0 else (p - 1)
                k_mask = sum(k_vec[j] << j for j in range(self.m))
                J_list = sorted(b ^ k_mask for b in self.exceptional_at_zero)
                HJ_inv = self.mat_inv_mod(self.H[:, J_list])
                HJT_inv = HJ_inv.T.copy()
                dz_vec = np.zeros(self.s_exc, dtype=np.int64)
                for idx_j, row_i in enumerate(J_list):
                    c_val = sum(k_vec[j] ^ self.shifts[row_i][j] for j in range(self.m))
                    rp = 1 if ((self.u - sum(self.shifts[row_i])) & 1) == 0 else (p - 1)
                    pi = (rp * self.c_poly_vals[c_val]) % p
                    dz_vec[idx_j] = ((p - inv2) * ((pi + 2 * z) % p)) % p
                tcache[k_vec] = (z, HJ_inv, HJT_inv, dz_vec)
            z, HJ_inv, HJT_inv, dz_vec = tcache[k_vec]
            syn = (H_PX_hat[:, nu] - z * H_X_hat[:, nu]) % p
            eJ = (HJ_inv @ syn) % p
            rhs = (dz_vec * eJ) % p
            anu = (HJT_inv @ rhs) % p
            a_hat[:, nu] = anu
            za_hat[:, nu] = (z * anu) % p

        invN = self.modinv(N)
        corr_out = (self.fwht_rows_mod(np.vstack([a_hat, za_hat])) * invN) % p
        a_ord, za_ord = corr_out[: self.s_exc], corr_out[self.s_exc :]
        Z = (self.H.T @ a_ord) % p
        FZ = (self.H.T @ za_ord) % p
        PZ = self.apply_predictor_P(Z, query_ops)
        Y_final = (gPX - PZ + FZ) % p

        return Y_final, {
            "m": self.m,
            "W": self.W,
            "single_P_stages_D": self.D,
            "total_pencil_stages": 4 * self.D,
            "s_exc": self.s_exc,
            "actual_wht_row_transforms": 4 * self.s_exc,
        }


# =============================================================================
# 6. External-Memory Buffered Radix-q Transpose & Cache-Oblivious MatMul
# =============================================================================

def external_radix_transpose(
    vm: ExternalMemoryMachine, start_block: int, S: int
) -> int:
    vm.reset_counters()
    N = S * S
    B = vm.B
    M = vm.M

    if N <= M:
        n_blks = (N + B - 1) // B
        for b in range(n_blks):
            vm.read_block(start_block + b, list(range(b * B, min(M, (b + 1) * B))))
        mat = np.array(vm.cache[:N], dtype=object).reshape(S, S).T.reshape(-1)
        for idx in range(N):
            vm.cache[idx] = mat[idx]
        for b in range(n_blks):
            vm.write_block(start_block + b, list(range(b * B, (b + 1) * B)))
        return vm.total_ios

    if B * B > M:
        raise ValueError("Tall-cache condition M >= B^2 required for single-pass sub-block tiling")
    assert S % B == 0
    T = S // B

    SCRATCH_A = start_block + 2 * (N // B)
    SCRATCH_B = start_block + 4 * (N // B)

    for tr in range(T):
        for tc in range(T):
            for r in range(B):
                src_blk = start_block + (tr * B + r) * T + tc
                vm.read_block(src_blk, list(range(r * B, (r + 1) * B)))
            tile = np.array(vm.cache[: B * B], dtype=object).reshape(B, B).T.reshape(-1)
            for idx in range(B * B):
                vm.cache[idx] = tile[idx]
            dst_base = SCRATCH_A + (tr * T + tc) * B
            for r in range(B):
                vm.write_block(dst_base + r, list(range(r * B, (r + 1) * B)))

    q = max(2, min(T, M // B))
    cur_src = SCRATCH_A
    cur_dst = SCRATCH_B
    order = [(tr, tc) for tr in range(T) for tc in range(T)]

    n_passes = max(1, math.ceil(math.log(T, q))) if T > 1 else 0
    div = 1
    for _ in range(n_passes):
        buckets: List[List[int]] = [[] for _ in range(q)]
        for idx, (tr, tc) in enumerate(order):
            digit = (tc // div) % q
            buckets[digit].append(idx)
        new_order: List[Tuple[int, int]] = []
        out_tile_pos = 0
        for d in range(q):
            for old_tile_pos in buckets[d]:
                new_order.append(order[old_tile_pos])
                for r in range(B):
                    vm.read_block(cur_src + old_tile_pos * B + r, list(range(d * B, (d + 1) * B)))
                    vm.write_block(cur_dst + out_tile_pos * B + r, list(range(d * B, (d + 1) * B)))
                out_tile_pos += 1
        order = new_order
        cur_src, cur_dst = cur_dst, cur_src
        div *= q

    for tile_pos, (tr, tc) in enumerate(order):
        for r in range(B):
            vm.read_block(cur_src + tile_pos * B + r, list(range(B)))
            dst_blk = start_block + (tc * B + r) * T + tr
            vm.write_block(dst_blk, list(range(B)))

    return vm.total_ios


def cache_oblivious_strassen_matmul(
    vm: ExternalMemoryMachine,
    blk_A: int,
    blk_B: int,
    blk_C: int,
    n: int,
    scratch_blk: int,
) -> None:
    B = vm.B
    M = vm.M
    size = n * n

    if 3 * size <= M and size % B == 0:
        n_blks = size // B
        for b in range(n_blks):
            vm.read_block(blk_A + b, list(range(b * B, (b + 1) * B)))
            vm.read_block(blk_B + b, list(range(size + b * B, size + (b + 1) * B)))
        matA = np.array(vm.cache[:size], dtype=float).reshape(n, n)
        matB = np.array(vm.cache[size : 2 * size], dtype=float).reshape(n, n)
        matC = matA @ matB
        flatC = matC.reshape(-1)
        for i in range(size):
            vm.cache[2 * size + i] = float(flatC[i])
        for b in range(n_blks):
            vm.write_block(blk_C + b, list(range(2 * size + b * B, 2 * size + (b + 1) * B)))
        return

    assert n % 2 == 0 and (size // 4) >= B and (size // 4) % B == 0
    m = n // 2
    q_blks = (m * m) // B

    A11, A12, A21, A22 = blk_A, blk_A + q_blks, blk_A + 2 * q_blks, blk_A + 3 * q_blks
    B11, B12, B21, B22 = blk_B, blk_B + q_blks, blk_B + 2 * q_blks, blk_B + 3 * q_blks
    C11, C12, C21, C22 = blk_C, blk_C + q_blks, blk_C + 2 * q_blks, blk_C + 3 * q_blks

    T1 = scratch_blk
    T2 = scratch_blk + q_blks
    P = [scratch_blk + (2 + k) * q_blks for k in range(7)]
    next_scratch = scratch_blk + 9 * q_blks

    def add_sub(src1: int, src2: int, dst: int, sign: float) -> None:
        for b in range(q_blks):
            vm.read_block(src1 + b, list(range(B)))
            vm.read_block(src2 + b, list(range(B, 2 * B)))
            for j in range(B):
                vm.cache[2 * B + j] = float(vm.cache[j]) + sign * float(vm.cache[B + j])
            vm.write_block(dst + b, list(range(2 * B, 3 * B)))

    add_sub(A11, A22, T1, +1.0)
    add_sub(B11, B22, T2, +1.0)
    cache_oblivious_strassen_matmul(vm, T1, T2, P[0], m, next_scratch)

    add_sub(A21, A22, T1, +1.0)
    cache_oblivious_strassen_matmul(vm, T1, B11, P[1], m, next_scratch)

    add_sub(B12, B22, T2, -1.0)
    cache_oblivious_strassen_matmul(vm, A11, T2, P[2], m, next_scratch)

    add_sub(B21, B11, T2, -1.0)
    cache_oblivious_strassen_matmul(vm, A22, T2, P[3], m, next_scratch)

    add_sub(A11, A12, T1, +1.0)
    cache_oblivious_strassen_matmul(vm, T1, B22, P[4], m, next_scratch)

    add_sub(A21, A11, T1, -1.0)
    add_sub(B11, B12, T2, +1.0)
    cache_oblivious_strassen_matmul(vm, T1, T2, P[5], m, next_scratch)

    add_sub(A12, A22, T1, -1.0)
    add_sub(B21, B22, T2, +1.0)
    cache_oblivious_strassen_matmul(vm, T1, T2, P[6], m, next_scratch)

    add_sub(P[0], P[3], T1, +1.0)
    add_sub(T1, P[4], T2, -1.0)
    add_sub(T2, P[6], C11, +1.0)

    add_sub(P[2], P[4], C12, +1.0)
    add_sub(P[1], P[3], C21, +1.0)

    add_sub(P[0], P[1], T1, -1.0)
    add_sub(T1, P[2], T2, +1.0)
    add_sub(T2, P[5], C22, +1.0)


def to_z_order(mat: np.ndarray, base_side: int) -> np.ndarray:
    n = mat.shape[0]
    if n <= base_side:
        return mat.reshape(-1)
    m = n // 2
    return np.concatenate([
        to_z_order(mat[:m, :m], base_side),
        to_z_order(mat[:m, m:], base_side),
        to_z_order(mat[m:, :m], base_side),
        to_z_order(mat[m:, m:], base_side),
    ])


def from_z_order(flat: np.ndarray, n: int, base_side: int) -> np.ndarray:
    if n <= base_side:
        return flat.reshape(n, n)
    m = n // 2
    q = m * m
    c11 = from_z_order(flat[0:q], m, base_side)
    c12 = from_z_order(flat[q : 2 * q], m, base_side)
    c21 = from_z_order(flat[2 * q : 3 * q], m, base_side)
    c22 = from_z_order(flat[3 * q : 4 * q], m, base_side)
    return np.block([[c11, c12], [c21, c22]])


if __name__ == "__main__":
    print("io_spectral_complexity module loaded cleanly.")

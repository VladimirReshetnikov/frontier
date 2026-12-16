"""Exact 3-CNF Tseitin encoder with linear-size binary adder tree for Route B (#3-SAT).

Implements Section 6 of the manuscript: converts any unweighted leaf instance
(U_act, H) and exact target cardinality j' <= k_rem into a 3-CNF formula whose
number of satisfying assignments equals the exact number of valid active-vertex
subsets of size j'.
"""

from __future__ import annotations

from dataclasses import dataclass
from math import ceil, log2
from typing import Dict, List, Sequence, Tuple

from branching import LeafInstance, poly_add, poly_mul_trunc, poly_shift_scale


@dataclass
class CNFBuilder:
    """Minimal Tseitin 3-CNF builder with 1-indexed Boolean variables."""

    num_vars: int = 0
    clauses: List[Tuple[int, ...]] = None  # type: ignore[assignment]

    def __post_init__(self) -> None:
        if self.clauses is None:
            self.clauses = []

    def new_var(self) -> int:
        self.num_vars += 1
        return self.num_vars

    def add_clause(self, *lits: int) -> None:
        assert 1 <= len(lits) <= 3, f"Clause width {len(lits)} exceeds 3."
        self.clauses.append(tuple(lits))

    def fix_const(self, v: int, val: int) -> None:
        self.add_clause(v if val else -v)

    def encode_and(self, a: int, b: int) -> int:
        """Create z <-> (a AND b)."""
        z = self.new_var()
        self.add_clause(-z, a)
        self.add_clause(-z, b)
        self.add_clause(z, -a, -b)
        return z

    def encode_or(self, a: int, b: int) -> int:
        """Create z <-> (a OR b)."""
        z = self.new_var()
        self.add_clause(z, -a)
        self.add_clause(z, -b)
        self.add_clause(-z, a, b)
        return z

    def encode_xor(self, a: int, b: int) -> int:
        """Create z <-> (a XOR b)."""
        z = self.new_var()
        self.add_clause(-z, a, b)
        self.add_clause(-z, -a, -b)
        self.add_clause(z, a, -b)
        self.add_clause(z, -a, b)
        return z

    def encode_half_adder(self, a: int, b: int) -> Tuple[int, int]:
        """Return (sum_bit, carry_bit) for a + b."""
        s = self.encode_xor(a, b)
        c = self.encode_and(a, b)
        return s, c

    def encode_full_adder(self, a: int, b: int, cin: int) -> Tuple[int, int]:
        """Return (sum_bit, carry_bit) for a + b + cin."""
        s1 = self.encode_xor(a, b)
        s = self.encode_xor(s1, cin)
        c1 = self.encode_and(a, b)
        c2 = self.encode_and(s1, cin)
        cout = self.encode_or(c1, c2)
        return s, cout

    def encode_binary_add(self, xs: Sequence[int], ys: Sequence[int]) -> List[int]:
        """Ripple-carry binary addition of two little-endian bit vectors."""
        m = max(len(xs), len(ys))
        out: List[int] = []
        carry: int | None = None
        for i in range(m):
            ai = xs[i] if i < len(xs) else None
            bi = ys[i] if i < len(ys) else None
            if ai is not None and bi is not None:
                if carry is None:
                    s, carry = self.encode_half_adder(ai, bi)
                else:
                    s, carry = self.encode_full_adder(ai, bi, carry)
                out.append(s)
            elif ai is not None or bi is not None:
                bit = ai if ai is not None else bi
                assert bit is not None
                if carry is None:
                    out.append(bit)
                else:
                    s, carry = self.encode_half_adder(bit, carry)
                    out.append(s)
        if carry is not None:
            out.append(carry)
        return out

    def encode_linear_bit_sum(self, bits: Sequence[int]) -> List[int]:
        """Sum N Boolean variables in O(N) gates via balanced binary adder tree.

        Returns little-endian binary representation of sum(bits).
        """
        if not bits:
            return []
        layer: List[List[int]] = [[b] for b in bits]
        while len(layer) > 1:
            nxt: List[List[int]] = []
            for i in range(0, len(layer), 2):
                if i + 1 < len(layer):
                    nxt.append(self.encode_binary_add(layer[i], layer[i + 1]))
                else:
                    nxt.append(layer[i])
            layer = nxt
        return layer[0]

    def encode_le_const(self, bits: Sequence[int], cap: int) -> int:
        """Create z <-> (int(bits) <= cap) where bits is little-endian."""
        # Build from LSB to MSB: le_i <-> (bits[0..i] <= cap[0..i]).
        if not bits:
            z = self.new_var()
            self.fix_const(z, 1 if cap >= 0 else 0)
            return z
        if cap < 0:
            z = self.new_var()
            self.fix_const(z, 0)
            return z
        if cap >= (1 << len(bits)) - 1:
            z = self.new_var()
            self.fix_const(z, 1)
            return z

        # Base bit 0: bits[0] <= cap_0.
        c0 = cap & 1
        if c0 == 1:
            le = self.new_var()
            self.fix_const(le, 1)
        else:
            le = -bits[0]

        for i in range(1, len(bits)):
            bi = bits[i]
            ci = (cap >> i) & 1
            if ci == 1:
                # (bi == 0) OR (bi == 1 AND le)  <=>  (-bi OR le)
                le = self.encode_or(-bi, le)
            else:
                # (bi == 0 AND le)
                le = self.encode_and(-bi, le)
        return le


def encode_leaf_to_3cnf(leaf: LeafInstance, target_j: int) -> CNFBuilder:
    """Encode an unweighted leaf instance at exact active cardinality target_j into 3-CNF."""
    cnf = CNFBuilder()
    u_act = leaf.active_vertices
    var_of: Dict[int, int] = {u: cnf.new_var() for u in u_act}
    und_set = set(leaf.undecided)

    # 1. Exact cardinality constraint: sum_{u in U_act} x_u == target_j.
    if not u_act:
        if target_j != 0:
            dummy = cnf.new_var()
            cnf.add_clause(dummy)
            cnf.add_clause(-dummy)
        return cnf

    sum_bits = cnf.encode_linear_bit_sum([var_of[u] for u in u_act])
    if target_j < 0 or target_j >= (1 << len(sum_bits)):
        dummy = cnf.new_var()
        cnf.add_clause(dummy)
        cnf.add_clause(-dummy)
        return cnf
    for i, b in enumerate(sum_bits):
        cnf.fix_const(b, (target_j >> i) & 1)

    # 2. Overloaded constraints: for each v in H, (x_v == 1) OR (sum_{u in adj_und[v]} (1 - x_u) <= r_v).
    for v in leaf.overloaded:
        rv = leaf.caps[v]
        nbrs = leaf.adj_und[v]
        if rv == 0:
            # Fast special case for r_v = 0: every neighbor u must be deleted if v is kept.
            if v in und_set:
                xv = var_of[v]
                for u in nbrs:
                    cnf.add_clause(xv, var_of[u])
            else:
                for u in nbrs:
                    cnf.add_clause(var_of[u])
        else:
            # Kept indicator bits are (-var_of[u]).
            kept_lits = [-var_of[u] for u in nbrs]
            # Introduce positive helper vars for negated literals so adder inputs are clean.
            kept_vars: List[int] = []
            for lit in kept_lits:
                kv = cnf.new_var()
                cnf.add_clause(-kv, lit)
                cnf.add_clause(kv, -lit)
                kept_vars.append(kv)
            deg_bits = cnf.encode_linear_bit_sum(kept_vars)
            le_flag = cnf.encode_le_const(deg_bits, rv)
            if v in und_set:
                cnf.add_clause(var_of[v], le_flag)
            else:
                cnf.add_clause(le_flag)
    return cnf


def count_3cnf_exhaustive(cnf: CNFBuilder, num_primary: int) -> int:
    """Exhaustive #3-SAT solver for tiny verification instances.

    Because every auxiliary Tseitin variable is functionally determined by the
    primary variables, we can verify both full-assignment counting on tiny
    formulas and propagation-based exact counting.
    """
    n_vars = cnf.num_vars
    clauses = cnf.clauses
    # Unit-propagation DPLL counter (exact on all CNF formulas).
    assign: List[int] = [0] * (n_vars + 1)  # 0=unassigned, 1=True, -1=False

    def dpll() -> int:
        trail: List[int] = []
        # Unit propagation.
        while True:
            propagated = False
            for cl in clauses:
                sat = False
                unassigned_lit = 0
                unassigned_cnt = 0
                for lit in cl:
                    v = abs(lit)
                    val = assign[v]
                    if (val == 1 and lit > 0) or (val == -1 and lit < 0):
                        sat = True
                        break
                    if val == 0:
                        unassigned_lit = lit
                        unassigned_cnt += 1
                if sat:
                    continue
                if unassigned_cnt == 0:
                    for tv in trail:
                        assign[tv] = 0
                    return 0
                if unassigned_cnt == 1:
                    v = abs(unassigned_lit)
                    assign[v] = 1 if unassigned_lit > 0 else -1
                    trail.append(v)
                    propagated = True
            if not propagated:
                break

        # Choose first unassigned variable (prefer primary variables first).
        pick = 0
        for v in range(1, n_vars + 1):
            if assign[v] == 0:
                pick = v
                break
        if pick == 0:
            for tv in trail:
                assign[tv] = 0
            return 1

        assign[pick] = 1
        c1 = dpll()
        assign[pick] = -1
        c2 = dpll()
        assign[pick] = 0
        for tv in trail:
            assign[tv] = 0
        return c1 + c2

    return dpll()


def solve_unweighted_via_3cnf(leaves: Sequence[LeafInstance], k: int) -> List[int]:
    """Count all unweighted solutions of size 0..k via Route B (3-CNF encoding)."""
    total = [0] * (k + 1)
    for leaf in leaves:
        m_u = len(leaf.active_vertices)
        p_act = [0] * (min(leaf.k_rem, m_u) + 1)
        for j in range(len(p_act)):
            cnf = encode_leaf_to_3cnf(leaf, j)
            p_act[j] = count_3cnf_exhaustive(cnf, m_u)
        p_free = [1]
        for _ in leaf.free_vertices:
            p_free = poly_mul_trunc(p_free, [1, 1], leaf.k_rem)
        p_leaf = poly_mul_trunc(p_act, p_free, leaf.k_rem)
        contrib = poly_shift_scale(p_leaf, leaf.used_k, leaf.prefix_weight, k)
        total = poly_add(total, contrib, k)
    return total

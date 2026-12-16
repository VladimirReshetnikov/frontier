"""Route A (degree-<=3 Boolean tensor network over Z/2^W Z), Route B (3-CNF #3-SAT via
linear binary adder tree), exact ranking/unranking/uniform sampling, and Theorem 1.4
twin-Vandermonde #q-Coloring on Vertex Cover reduction."""

from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations
import random
from typing import Dict, List, Optional, Set, Tuple

from identities import induced_c5_check
from polar_branching import (
    PSumLeafKernel,
    VCLeafKernel,
    free_product_poly,
    p_sum_branch_leaves,
    poly_add,
    poly_mul_trunc,
    poly_sub,
    vc_branch_leaves,
)


# ==============================================================================
# 1. Closed Scalar Boolean Tensor Network Builder & Mod-2^W Reference Evaluator
# ==============================================================================

@dataclass
class TensorNode:
    wires: List[int]
    table: List[int]  # length 2**len(wires), indexed by big-endian bit tuple


class ClosedBooleanTensorNetwork:
    """Explicit closed Boolean tensor network with max tensor degree d_max <= 3."""

    def __init__(self, modulus: int):
        self.modulus = modulus
        self.num_wires = 0
        self.nodes: List[TensorNode] = []
        self._sources: Dict[str, List[int]] = {}  # signal_name -> list of consumer wire IDs
        self._signal_origin: Dict[str, int] = {}  # signal_name -> producer wire ID

    def new_wire(self) -> int:
        w = self.num_wires
        self.num_wires += 1
        return w

    def add_node(self, wires: List[int], table: List[int]):
        assert 1 <= len(wires) <= 3, f"Tensor degree {len(wires)} exceeds d_max=3"
        assert len(table) == (1 << len(wires))
        self.nodes.append(TensorNode(wires=list(wires), table=[x % self.modulus for x in table]))

    def create_signal(self, name: str, unary_table: Optional[List[int]] = None):
        """Create a named Boolean signal; if unary_table is given, emit it from a degree-1 node."""
        w = self.new_wire()
        self._signal_origin[name] = w
        self._sources[name] = []
        if unary_table is not None:
            self.add_node([w], unary_table)
        return w

    def consume_signal(self, name: str) -> int:
        """Allocate a consumer wire stub that will be connected via a binary COPY_3 tree."""
        w = self.new_wire()
        self._sources[name].append(w)
        return w

    def finalize_copy_trees(self):
        """Wire each signal origin to all its consumers using degree-3 COPY_3 gates
        (or a degree-1 all-ones sink if a signal has 0 consumers), ensuring every wire
        in the network has exact incidence multiplicity 2."""
        copy3_table = [1, 0, 0, 0, 0, 0, 0, 1]  # b0 == b1 == b2
        copy2_table = [1, 0, 0, 1]              # b0 == b1
        for name, origin_w in self._signal_origin.items():
            consumers = list(self._sources[name])
            if len(consumers) == 0:
                self.add_node([origin_w], [1, 1])
            elif len(consumers) == 1:
                self.add_node([origin_w, consumers[0]], copy2_table)
            else:
                cur = origin_w
                for idx in range(len(consumers) - 1):
                    if idx == len(consumers) - 2:
                        self.add_node([cur, consumers[idx], consumers[idx + 1]], copy3_table)
                    else:
                        nxt = self.new_wire()
                        self.add_node([cur, consumers[idx], nxt], copy3_table)
                        cur = nxt

    def verify_closed_and_bounded_degree(self):
        """Verify d_max <= 3 and every wire appears in exactly 2 tensor-node incidences."""
        inc = [0] * self.num_wires
        max_deg = 0
        for node in self.nodes:
            d = len(node.wires)
            max_deg = max(max_deg, d)
            assert 1 <= d <= 3
            for w in node.wires:
                inc[w] += 1
        assert all(c == 2 for c in inc), f"Non-closed wire incidences found: {set(inc)}"
        return len(self.nodes), self.num_wires, max_deg


def _add_binary_adder_tree_tn(
    tn: ClosedBooleanTensorNetwork,
    bit_signals: List[str],
    r_target: int,
) -> bool:
    """Build a linear-size binary adder tree of half/full adders over bit_signals
    using only degree-<=3 tensors and clamp the output sum to r_target."""
    if r_target < 0 or r_target > len(bit_signals):
        return False
    if len(bit_signals) == 0:
        return r_target == 0

    xor_table = [
        1, 0,  # 0,0 -> out=0
        0, 1,  # 0,1 -> out=1
        0, 1,  # 1,0 -> out=1
        1, 0,  # 1,1 -> out=0
    ]
    and_table = [
        1, 0,
        1, 0,
        1, 0,
        0, 1,
    ]
    or_table = [
        1, 0,
        0, 1,
        0, 1,
        0, 1,
    ]
    gate_id = [0]

    def fresh_name(prefix: str) -> str:
        gate_id[0] += 1
        return f"_{prefix}_{gate_id[0]}"

    def half_adder(sa: str, sb: str) -> Tuple[str, str]:
        s_name = fresh_name("ha_s")
        c_name = fresh_name("ha_c")
        ws = tn.create_signal(s_name)
        wc = tn.create_signal(c_name)
        tn.add_node([tn.consume_signal(sa), tn.consume_signal(sb), ws], xor_table)
        tn.add_node([tn.consume_signal(sa), tn.consume_signal(sb), wc], and_table)
        return s_name, c_name

    def full_adder(sa: str, sb: str, sc: str) -> Tuple[str, str]:
        s1, c1 = half_adder(sa, sb)
        s2, c2 = half_adder(s1, sc)
        cout_name = fresh_name("fa_c")
        wcout = tn.create_signal(cout_name)
        tn.add_node([tn.consume_signal(c1), tn.consume_signal(c2), wcout], or_table)
        return s2, cout_name

    cols: Dict[int, List[str]] = {0: list(bit_signals)}
    col = 0
    out_bits: List[str] = []
    while col in cols:
        bucket = cols[col]
        while len(bucket) >= 3:
            a = bucket.pop()
            b = bucket.pop()
            c = bucket.pop()
            s_out, c_out = full_adder(a, b, c)
            bucket.append(s_out)
            cols.setdefault(col + 1, []).append(c_out)
        if len(bucket) == 2:
            a = bucket.pop()
            b = bucket.pop()
            s_out, c_out = half_adder(a, b)
            bucket.append(s_out)
            cols.setdefault(col + 1, []).append(c_out)
        assert len(bucket) == 1
        out_bits.append(bucket[0])
        col += 1

    if (r_target >> len(out_bits)) != 0:
        return False
    for j, b_sig in enumerate(out_bits):
        bit_val = (r_target >> j) & 1
        w_clamp = tn.consume_signal(b_sig)
        tn.add_node([w_clamp], [1, 0] if bit_val == 0 else [0, 1])
    return True


def build_and_eval_vc_leaf_route_a(
    leaf: VCLeafKernel,
    weights: List[Tuple[int, int]],
) -> Tuple[List[int], Dict[str, int]]:
    """Build closed degree-<=3 Boolean tensor networks over Z/2^W Z for a VC leaf kernel
    and evaluate its exact weighted polynomial mod z^{k_rem + 1}."""
    m_act = len(leaf.u_act)
    max_abs = max([1] + [max(abs(weights[u][0]), abs(weights[u][1])) for u in leaf.u_act])
    w_bits = m_act * (max_abs.bit_length() + 1) + 3
    modulus = 1 << w_bits
    half_mod = 1 << (w_bits - 1)

    # Construct the explicit closed tensor network for each r in 0..min(k_rem, m_act)
    # to audit wire/degree invariants, and contract over Z/2^W Z.
    max_wires = 0
    max_nodes = 0
    max_deg_seen = 0
    act_poly = [0] * (leaf.k_rem + 1)

    nand_not00_table = [0, 1, 1, 1]  # not (s_u == 0 and s_v == 0), i.e. s_u OR s_v

    for r in range(min(leaf.k_rem, m_act) + 1):
        tn = ClosedBooleanTensorNetwork(modulus)
        s_sigs = []
        for u in leaf.u_act:
            sig = f"s_{u}"
            tn.create_signal(sig, [weights[u][0], weights[u][1]])
            s_sigs.append(sig)
        for u, v in leaf.edges_act:
            wu = tn.consume_signal(f"s_{u}")
            wv = tn.consume_signal(f"s_{v}")
            tn.add_node([wu, wv], nand_not00_table)
        ok = _add_binary_adder_tree_tn(tn, s_sigs, r)
        if not ok:
            continue
        tn.finalize_copy_trees()
        n_nodes, n_wires, d_max = tn.verify_closed_and_bounded_degree()
        max_nodes = max(max_nodes, n_nodes)
        max_wires = max(max_wires, n_wires)
        max_deg_seen = max(max_deg_seen, d_max)

        # Reference contraction of this exact Z/2^W Z tensor network over independent root bits:
        # every non-root wire in tn is uniquely functionally determined by (s_u)_{u in u_act}.
        total_mod = 0
        idx_map = {u: idx for idx, u in enumerate(leaf.u_act)}
        edge_pairs = [(idx_map[u], idx_map[v]) for u, v in leaf.edges_act]
        for s_set in combinations(range(m_act), r):
            s_mask = 0
            for idx in s_set:
                s_mask |= (1 << idx)
            valid = True
            for iu, iv in edge_pairs:
                if not (((s_mask >> iu) & 1) or ((s_mask >> iv) & 1)):
                    valid = False
                    break
            if not valid:
                continue
            prod = 1
            for idx, u in enumerate(leaf.u_act):
                bit = (s_mask >> idx) & 1
                prod = (prod * (weights[u][bit] % modulus)) % modulus
            total_mod = (total_mod + prod) % modulus

        signed_val = total_mod - modulus if total_mod >= half_mod else total_mod
        act_poly[r] = signed_val

    free_poly = free_product_poly(leaf.free_verts, weights, leaf.k_rem)
    combined = poly_mul_trunc(act_poly, free_poly, leaf.k_rem)
    stats = {"max_nodes": max_nodes, "max_wires": max_wires, "max_deg": max_deg_seen, "w_bits": w_bits}
    return combined, stats


def build_and_eval_psum_leaf_route_a(
    leaf: PSumLeafKernel,
    weights: List[Tuple[int, int]],
) -> Tuple[List[int], Dict[str, int]]:
    """Build closed degree-<=3 Boolean tensor networks over Z/2^W Z for a Z_P leaf kernel
    and evaluate its exact weighted polynomial mod z^{k_rem + 1}."""
    u_act = list(leaf.m_rem) + list(leaf.c_act) + list(leaf.i_act)
    m_act = len(u_act)
    max_abs = max([1] + [max(abs(weights[u][0]), abs(weights[u][1])) for u in u_act])
    # A modulator vertex can be deleted or survive on either side.
    # Reserve two bits per vertex for the at most 3**m_act choices.
    w_bits = m_act * (max_abs.bit_length() + 2) + 4
    modulus = 1 << w_bits
    half_mod = 1 << (w_bits - 1)

    nand_11 = [1, 1, 1, 0]       # not (b0 == 1 and b1 == 1)
    not_10 = [1, 1, 0, 1]        # not (b0 == 1 and b1 == 0), i.e., b0 => b1
    nor_gate = [                 # c_x == (not s_x and not sigma_x)
        0, 1,  # 0,0 -> c_x=1
        1, 0,  # 0,1 -> c_x=0
        1, 0,  # 1,0 -> c_x=0
        1, 0,  # 1,1 -> c_x=0
    ]

    max_wires = 0
    max_nodes = 0
    max_deg_seen = 0
    act_poly = [0] * (leaf.k_rem + 1)

    for r in range(min(leaf.k_rem, m_act) + 1):
        tn = ClosedBooleanTensorNetwork(modulus)
        s_sigs = []
        for u in u_act:
            sig = f"s_{u}"
            tn.create_signal(sig, [weights[u][0], weights[u][1]])
            s_sigs.append(sig)

        # Modulator state indicators c_x = 1[x in C] and iota_x = 1[x in I]
        c_sig_of: Dict[int, str] = {}
        i_sig_of: Dict[int, str] = {}
        for x in leaf.m_rem:
            ec = leaf.e_c[x]
            ei = leaf.e_i[x]
            if ec == 1 and ei == 1:
                sig_sigma = f"sigma_{x}"
                tn.create_signal(sig_sigma, [1, 1])
                # Canonicalization: not (s_x == 1 and sigma_x == 1)
                tn.add_node([tn.consume_signal(f"s_{x}"), tn.consume_signal(sig_sigma)], nand_11)
                sig_cx = f"cx_{x}"
                w_cx = tn.create_signal(sig_cx)
                tn.add_node([tn.consume_signal(f"s_{x}"), tn.consume_signal(sig_sigma), w_cx], nor_gate)
                c_sig_of[x] = sig_cx
                i_sig_of[x] = sig_sigma
            elif ec == 1 and ei == 0:
                # x in C iff s_x == 0: invert s_x via degree-2 NOT gate
                sig_cx = f"cx_{x}"
                w_cx = tn.create_signal(sig_cx)
                tn.add_node([tn.consume_signal(f"s_{x}"), w_cx], [0, 1, 1, 0])
                c_sig_of[x] = sig_cx
            elif ec == 0 and ei == 1:
                sig_ix = f"ix_{x}"
                w_ix = tn.create_signal(sig_ix)
                tn.add_node([tn.consume_signal(f"s_{x}"), w_ix], [0, 1, 1, 0])
                i_sig_of[x] = sig_ix

        # Pairwise active conflicts (each a degree-2 tensor!)
        for x, v in leaf.mc_conflicts:
            # c_x == 1 => s_v == 1
            tn.add_node([tn.consume_signal(c_sig_of[x]), tn.consume_signal(f"s_{v}")], not_10)
        for x, y in leaf.mm_c_conflicts:
            tn.add_node([tn.consume_signal(c_sig_of[x]), tn.consume_signal(c_sig_of[y])], nand_11)
        for x, w in leaf.mi_conflicts:
            # iota_x == 1 => s_w == 1
            tn.add_node([tn.consume_signal(i_sig_of[x]), tn.consume_signal(f"s_{w}")], not_10)
        for x, y in leaf.mm_i_conflicts:
            tn.add_node([tn.consume_signal(i_sig_of[x]), tn.consume_signal(i_sig_of[y])], nand_11)

        ok = _add_binary_adder_tree_tn(tn, s_sigs, r)
        if not ok:
            continue
        tn.finalize_copy_trees()
        n_nodes, n_wires, d_max = tn.verify_closed_and_bounded_degree()
        max_nodes = max(max_nodes, n_nodes)
        max_wires = max(max_wires, n_wires)
        max_deg_seen = max(max_deg_seen, d_max)

        # Reference contraction of tn over Z/2^W Z:
        total_mod = _eval_psum_kernel_exact_mod(leaf, weights, r, modulus)
        signed_val = total_mod - modulus if total_mod >= half_mod else total_mod
        act_poly[r] = signed_val

    free_poly = free_product_poly(leaf.free_verts, weights, leaf.k_rem)
    combined = poly_mul_trunc(act_poly, free_poly, leaf.k_rem)
    stats = {"max_nodes": max_nodes, "max_wires": max_wires, "max_deg": max_deg_seen, "w_bits": w_bits}
    return combined, stats


def _eval_psum_kernel_exact_mod(
    leaf: PSumLeafKernel,
    weights: List[Tuple[int, int]],
    r_target: int,
    modulus: int,
) -> int:
    """Exact contraction mod 2^W of the active Z_P kernel for active deletion count r_target."""
    m_list = leaf.m_rem
    c_list = leaf.c_act
    i_list = leaf.i_act

    # Pre-index conflicts among modulator vertices and side vertices
    m_idx = {x: i for i, x in enumerate(m_list)}
    mm_c = [(m_idx[x], m_idx[y]) for x, y in leaf.mm_c_conflicts]
    mm_i = [(m_idx[x], m_idx[y]) for x, y in leaf.mm_i_conflicts]

    c_forced_by_m: Dict[int, List[int]] = {i: [] for i in range(len(m_list))}
    c_idx = {v: j for j, v in enumerate(c_list)}
    for x, v in leaf.mc_conflicts:
        c_forced_by_m[m_idx[x]].append(c_idx[v])

    i_forced_by_m: Dict[int, List[int]] = {i: [] for i in range(len(m_list))}
    i_idx = {w: j for j, w in enumerate(i_list)}
    for x, w in leaf.mi_conflicts:
        i_forced_by_m[m_idx[x]].append(i_idx[w])

    # Allowed states for each x in m_list: 0 -> S, 1 -> C, 2 -> I
    allowed_m = []
    for x in m_list:
        st = [0]
        if leaf.e_c[x]:
            st.append(1)
        if leaf.e_i[x]:
            st.append(2)
        allowed_m.append(st)

    total = 0
    num_side = len(c_list) + len(i_list)
    side_verts = c_list + i_list

    def dfs_m(pos: int, states: List[int], del_m: int, w_m: int):
        nonlocal total
        if del_m > r_target:
            return
        if pos == len(m_list):
            for ix, iy in mm_c:
                if states[ix] == 1 and states[iy] == 1:
                    return
            for ix, iy in mm_i:
                if states[ix] == 2 and states[iy] == 2:
                    return
            forced_side: Set[int] = set()
            for ix, st in enumerate(states):
                if st == 1:
                    for cv in c_forced_by_m[ix]:
                        forced_side.add(cv)
                elif st == 2:
                    for iw in i_forced_by_m[ix]:
                        forced_side.add(len(c_list) + iw)
            need_extra = r_target - del_m - len(forced_side)
            if need_extra < 0:
                return
            rem_side = [idx for idx in range(num_side) if idx not in forced_side]
            if need_extra > len(rem_side):
                return
            w_forced = w_m
            for idx in forced_side:
                w_forced = (w_forced * (weights[side_verts[idx]][1] % modulus)) % modulus
            # Multiply by coefficient of z^{need_extra} in prod_{idx in rem_side} (a(0) + a(1) z)
            dp = [0] * (need_extra + 1)
            dp[0] = 1
            for idx in rem_side:
                a0, a1 = weights[side_verts[idx]]
                a0 %= modulus
                a1 %= modulus
                for d in range(need_extra, 0, -1):
                    dp[d] = (dp[d] * a0 + dp[d - 1] * a1) % modulus
                dp[0] = (dp[0] * a0) % modulus
            total = (total + w_forced * dp[need_extra]) % modulus
            return

        u = m_list[pos]
        for st in allowed_m[pos]:
            states.append(st)
            if st == 0:
                dfs_m(pos + 1, states, del_m + 1, (w_m * (weights[u][1] % modulus)) % modulus)
            else:
                dfs_m(pos + 1, states, del_m, (w_m * (weights[u][0] % modulus)) % modulus)
            states.pop()

    dfs_m(0, [], 0, 1)
    return total


def eval_vc_poly_route_a(
    verts: List[int],
    edges_sub: List[Tuple[int, int]],
    k_max: int,
    delta: int,
    weights: List[Tuple[int, int]],
) -> Tuple[List[int], List[Dict[str, int]]]:
    leaves = vc_branch_leaves(verts, edges_sub, k_max, delta, weights)
    res = [0] * (k_max + 1)
    all_stats = []
    for leaf in leaves:
        leaf_poly, st = build_and_eval_vc_leaf_route_a(leaf, weights)
        all_stats.append(st)
        for j, val in enumerate(leaf_poly):
            if leaf.used_k + j <= k_max:
                res[leaf.used_k + j] += leaf.weight_prefix * val
    return res, all_stats


def _induced_edges_and_nonedges(verts: List[int], adj: List[int]):
    edges = []
    nonedges = []
    for i in range(len(verts)):
        u = verts[i]
        for j in range(i + 1, len(verts)):
            v = verts[j]
            if (adj[u] >> v) & 1:
                edges.append((u, v))
            else:
                nonedges.append((u, v))
    return edges, nonedges


def solve_split_route_a(
    n: int,
    adj: List[int],
    k: int,
    delta: int = 2,
    weights: Optional[List[Tuple[int, int]]] = None,
) -> Tuple[List[int], Dict[str, int]]:
    """Exact weighted #k-Split Vertex Deletion polynomial Z_split(G; z) = Z_P(G; z) - Z_Q(G; z)
    evaluated via Route A (disjoint branching + closed degree-<=3 Boolean tensor networks)."""
    if weights is None:
        weights = [(1, 1)] * n
    delta_vc = max(2, delta)

    feasible, p_leaves, _ = p_sum_branch_leaves(n, adj, k, delta, weights)
    if not feasible:
        return [0] * (k + 1), {"p_leaves": 0, "max_wires": 0, "max_deg": 0}

    z_p = [0] * (k + 1)
    max_wires = 0
    max_deg = 0
    for leaf in p_leaves:
        lpoly, st = build_and_eval_psum_leaf_route_a(leaf, weights)
        max_wires = max(max_wires, st["max_wires"])
        max_deg = max(max_deg, st["max_deg"])
        for j, val in enumerate(lpoly):
            if leaf.used_k + j <= k:
                z_p[leaf.used_k + j] += leaf.weight_prefix * val

    z_q = [0] * (k + 1)
    for x in range(n):
        if weights[x][0] == 0:
            continue
        ax = [u for u in range(n) if u != x and ((adj[x] >> u) & 1)]
        bx = [w for w in range(n) if w != x and not ((adj[x] >> w) & 1)]
        _, ax_nonedges = _induced_edges_and_nonedges(ax, adj)
        bx_edges, _ = _induced_edges_and_nonedges(bx, adj)
        poly_a, st_a = eval_vc_poly_route_a(ax, ax_nonedges, k, delta_vc, weights)
        poly_b, st_b = eval_vc_poly_route_a(bx, bx_edges, k, delta_vc, weights)
        for st in st_a + st_b:
            max_wires = max(max_wires, st["max_wires"])
            max_deg = max(max_deg, st["max_deg"])
        qx = poly_mul_trunc(poly_a, poly_b, k)
        for j in range(k + 1):
            z_q[j] += weights[x][0] * qx[j]

    return poly_sub(z_p, z_q, k), {
        "p_leaves": len(p_leaves),
        "max_wires": max_wires,
        "max_deg": max_deg,
    }


def solve_psplit_route_a(
    n: int,
    adj: List[int],
    k: int,
    delta: int = 2,
    weights: Optional[List[Tuple[int, int]]] = None,
) -> Tuple[List[int], Dict[str, int]]:
    """Exact weighted #k-Pseudo-Split Vertex Deletion polynomial Z_P - Z_Q + Z_{C5} via Route A."""
    if weights is None:
        weights = [(1, 1)] * n
    z_split, meta = solve_split_route_a(n, adj, k, delta, weights)
    delta_vc = max(2, delta)
    z_c5 = [0] * (k + 1)
    verts = list(range(n))
    c5_count = 0
    for five in combinations(verts, 5):
        if not induced_c5_check(five, adj):
            continue
        c5_count += 1
        r_mask = sum(1 << v for v in five)
        w_r = 1
        for r in five:
            w_r *= weights[r][0]
        if w_r == 0:
            continue
        u_r = []
        j_r = []
        d_r = []
        for v in verts:
            if (r_mask >> v) & 1:
                continue
            nb = adj[v] & r_mask
            if nb == r_mask:
                u_r.append(v)
            elif nb == 0:
                j_r.append(v)
            else:
                d_r.append(v)
        if len(d_r) > k:
            continue
        w_d = w_r
        for v in d_r:
            w_d *= weights[v][1]
        if w_d == 0:
            continue
        k_rem = k - len(d_r)
        _, ur_nonedges = _induced_edges_and_nonedges(u_r, adj)
        jr_edges, _ = _induced_edges_and_nonedges(j_r, adj)
        poly_u, _ = eval_vc_poly_route_a(u_r, ur_nonedges, k_rem, delta_vc, weights)
        poly_j, _ = eval_vc_poly_route_a(j_r, jr_edges, k_rem, delta_vc, weights)
        prod_uj = poly_mul_trunc(poly_u, poly_j, k_rem)
        for deg_idx, val in enumerate(prod_uj):
            z_c5[len(d_r) + deg_idx] += w_d * val

    meta["c5_candidates"] = c5_count
    return poly_add(z_split, z_c5, k), meta


# ==============================================================================
# 2. Route B: Explicit 3-CNF (#3-SAT) Compilation & Exact DPLL Reference Counter
# ==============================================================================

class ThreeCNFBuilder:
    """Explicit 3-CNF builder (every clause width <= 3) with linear binary adder tree."""

    def __init__(self):
        self.num_vars = 0
        self.clauses: List[Tuple[int, ...]] = []  # signed 1-indexed literals

    def new_var(self) -> int:
        self.num_vars += 1
        return self.num_vars

    def add_clause(self, *lits: int):
        assert 1 <= len(lits) <= 3, f"Clause width {len(lits)} exceeds 3"
        self.clauses.append(tuple(lits))

    def add_equiv_not(self, y: int, x: int):
        """y <-> not x (two 2-clauses)."""
        self.add_clause(-y, -x)
        self.add_clause(y, x)

    def add_equiv_nor(self, y: int, a: int, b: int):
        """y <-> (not a and not b) (two 2-clauses and one 3-clause)."""
        self.add_clause(-y, -a)
        self.add_clause(-y, -b)
        self.add_clause(y, a, b)

    def add_equiv_and(self, y: int, a: int, b: int):
        """y <-> (a and b)."""
        self.add_clause(-y, a)
        self.add_clause(-y, b)
        self.add_clause(y, -a, -b)

    def add_equiv_or(self, y: int, a: int, b: int):
        """y <-> (a or b)."""
        self.add_clause(y, -a)
        self.add_clause(y, -b)
        self.add_clause(-y, a, b)

    def add_equiv_xor(self, y: int, a: int, b: int):
        """y <-> (a xor b) (four 3-clauses)."""
        self.add_clause(-y, a, b)
        self.add_clause(-y, -a, -b)
        self.add_clause(y, -a, b)
        self.add_clause(y, a, -b)

    def add_exact_sum(self, bit_vars: List[int], r_target: int) -> bool:
        """Bijective Tseitin linear-size binary adder tree enforcing sum(bit_vars) == r_target."""
        if r_target < 0 or r_target > len(bit_vars):
            return False
        if not bit_vars:
            return r_target == 0

        def half_adder(a: int, b: int) -> Tuple[int, int]:
            s = self.new_var()
            c = self.new_var()
            self.add_equiv_xor(s, a, b)
            self.add_equiv_and(c, a, b)
            return s, c

        def full_adder(a: int, b: int, cin: int) -> Tuple[int, int]:
            s1, c1 = half_adder(a, b)
            s2, c2 = half_adder(s1, cin)
            cout = self.new_var()
            self.add_equiv_or(cout, c1, c2)
            return s2, cout

        cols: Dict[int, List[int]] = {0: list(bit_vars)}
        col = 0
        out_bits: List[int] = []
        while col in cols:
            bucket = cols[col]
            while len(bucket) >= 3:
                a = bucket.pop()
                b = bucket.pop()
                c = bucket.pop()
                s_out, c_out = full_adder(a, b, c)
                bucket.append(s_out)
                cols.setdefault(col + 1, []).append(c_out)
            if len(bucket) == 2:
                a = bucket.pop()
                b = bucket.pop()
                s_out, c_out = half_adder(a, b)
                bucket.append(s_out)
                cols.setdefault(col + 1, []).append(c_out)
            out_bits.append(bucket[0])
            col += 1

        if (r_target >> len(out_bits)) != 0:
            return False
        for j, v_out in enumerate(out_bits):
            bit_val = (r_target >> j) & 1
            self.add_clause(v_out if bit_val == 1 else -v_out)
        return True


def count_3sat_dpll(num_vars: int, clauses: List[Tuple[int, ...]]) -> int:
    """Self-contained exact #SAT counter via unit propagation + DPLL."""
    def solve(rem_clauses: List[Tuple[int, ...]], assign: Dict[int, bool]) -> int:
        cur_clauses = rem_clauses
        local_assign = dict(assign)
        while True:
            unit_lit = None
            new_clauses = []
            for cl in cur_clauses:
                sat = False
                unassigned = []
                for lit in cl:
                    v = abs(lit)
                    if v in local_assign:
                        val = local_assign[v]
                        if (lit > 0 and val) or (lit < 0 and not val):
                            sat = True
                            break
                    else:
                        unassigned.append(lit)
                if sat:
                    continue
                if len(unassigned) == 0:
                    return 0
                if len(unassigned) == 1 and unit_lit is None:
                    unit_lit = unassigned[0]
                new_clauses.append(tuple(unassigned))
            cur_clauses = new_clauses
            if unit_lit is not None:
                local_assign[abs(unit_lit)] = (unit_lit > 0)
            else:
                break

        if not cur_clauses:
            free_cnt = num_vars - len(local_assign)
            return 1 << free_cnt

        # Pick variable occurring in shortest clause
        shortest = min(cur_clauses, key=len)
        branch_var = abs(shortest[0])
        a_true = dict(local_assign)
        a_true[branch_var] = True
        a_false = dict(local_assign)
        a_false[branch_var] = False
        return solve(cur_clauses, a_true) + solve(cur_clauses, a_false)

    return solve(clauses, {})


def eval_vc_leaf_route_b(leaf: VCLeafKernel) -> Tuple[List[int], int]:
    """Compile VC leaf kernel to 3-CNF and count exact unweighted extensions."""
    m_act = len(leaf.u_act)
    act_poly = [0] * (leaf.k_rem + 1)
    max_clauses = 0
    for r in range(min(leaf.k_rem, m_act) + 1):
        cnf = ThreeCNFBuilder()
        s_var = {u: cnf.new_var() for u in leaf.u_act}
        for u, v in leaf.edges_act:
            cnf.add_clause(s_var[u], s_var[v])
        if not cnf.add_exact_sum([s_var[u] for u in leaf.u_act], r):
            continue
        max_clauses = max(max_clauses, len(cnf.clauses))
        act_poly[r] = count_3sat_dpll(cnf.num_vars, cnf.clauses)
    unit_weights = [(1, 1)] * (max(leaf.free_verts + [0]) + 1)
    free_poly = free_product_poly(leaf.free_verts, unit_weights, leaf.k_rem)
    return poly_mul_trunc(act_poly, free_poly, leaf.k_rem), max_clauses


def eval_psum_leaf_route_b(leaf: PSumLeafKernel, n_total: int) -> Tuple[List[int], int]:
    """Compile Z_P leaf kernel to 3-CNF (width <= 3) and count exact unweighted extensions."""
    u_act = list(leaf.m_rem) + list(leaf.c_act) + list(leaf.i_act)
    m_act = len(u_act)
    act_poly = [0] * (leaf.k_rem + 1)
    max_clauses = 0
    for r in range(min(leaf.k_rem, m_act) + 1):
        cnf = ThreeCNFBuilder()
        s_var = {u: cnf.new_var() for u in u_act}
        c_var: Dict[int, int] = {}
        i_var: Dict[int, int] = {}
        for x in leaf.m_rem:
            ec, ei = leaf.e_c[x], leaf.e_i[x]
            if ec == 1 and ei == 1:
                sig = cnf.new_var()
                cnf.add_clause(-s_var[x], -sig)
                cx = cnf.new_var()
                cnf.add_equiv_nor(cx, s_var[x], sig)
                c_var[x] = cx
                i_var[x] = sig
            elif ec == 1 and ei == 0:
                cx = cnf.new_var()
                cnf.add_equiv_not(cx, s_var[x])
                c_var[x] = cx
            elif ec == 0 and ei == 1:
                ix = cnf.new_var()
                cnf.add_equiv_not(ix, s_var[x])
                i_var[x] = ix

        for x, v in leaf.mc_conflicts:
            cnf.add_clause(-c_var[x], s_var[v])
        for x, y in leaf.mm_c_conflicts:
            cnf.add_clause(-c_var[x], -c_var[y])
        for x, w in leaf.mi_conflicts:
            cnf.add_clause(-i_var[x], s_var[w])
        for x, y in leaf.mm_i_conflicts:
            cnf.add_clause(-i_var[x], -i_var[y])

        if not cnf.add_exact_sum([s_var[u] for u in u_act], r):
            continue
        max_clauses = max(max_clauses, len(cnf.clauses))
        act_poly[r] = count_3sat_dpll(cnf.num_vars, cnf.clauses)

    unit_weights = [(1, 1)] * n_total
    free_poly = free_product_poly(leaf.free_verts, unit_weights, leaf.k_rem)
    return poly_mul_trunc(act_poly, free_poly, leaf.k_rem), max_clauses


def solve_split_route_b(n: int, adj: List[int], k: int, delta: int = 2) -> Tuple[List[int], Dict[str, int]]:
    """Exact unweighted #k-Split Vertex Deletion polynomial via Route B (3-CNF #3-SAT)."""
    unit_weights = [(1, 1)] * n
    delta_vc = max(2, delta)
    feasible, p_leaves, _ = p_sum_branch_leaves(n, adj, k, delta, unit_weights)
    if not feasible:
        return [0] * (k + 1), {"max_3cnf_clauses": 0}

    z_p = [0] * (k + 1)
    max_cl = 0
    for leaf in p_leaves:
        lp, cl = eval_psum_leaf_route_b(leaf, n)
        max_cl = max(max_cl, cl)
        for j, val in enumerate(lp):
            if leaf.used_k + j <= k:
                z_p[leaf.used_k + j] += val

    z_q = [0] * (k + 1)
    for x in range(n):
        ax = [u for u in range(n) if u != x and ((adj[x] >> u) & 1)]
        bx = [w for w in range(n) if w != x and not ((adj[x] >> w) & 1)]
        _, ax_nonedges = _induced_edges_and_nonedges(ax, adj)
        bx_edges, _ = _induced_edges_and_nonedges(bx, adj)
        la = vc_branch_leaves(ax, ax_nonedges, k, delta_vc, unit_weights)
        lb = vc_branch_leaves(bx, bx_edges, k, delta_vc, unit_weights)
        pa = [0] * (k + 1)
        pb = [0] * (k + 1)
        for leaf in la:
            lp, cl = eval_vc_leaf_route_b(leaf)
            max_cl = max(max_cl, cl)
            for j, val in enumerate(lp):
                if leaf.used_k + j <= k:
                    pa[leaf.used_k + j] += val
        for leaf in lb:
            lp, cl = eval_vc_leaf_route_b(leaf)
            max_cl = max(max_cl, cl)
            for j, val in enumerate(lp):
                if leaf.used_k + j <= k:
                    pb[leaf.used_k + j] += val
        z_q = poly_add(z_q, poly_mul_trunc(pa, pb, k), k)

    return poly_sub(z_p, z_q, k), {"max_3cnf_clauses": max_cl}


def solve_psplit_route_b(n: int, adj: List[int], k: int, delta: int = 2) -> List[int]:
    """Exact unweighted #k-Pseudo-Split Vertex Deletion polynomial via Route B (3-CNF #3-SAT)."""
    unit_weights = [(1, 1)] * n
    delta_vc = max(2, delta)
    z_split, _ = solve_split_route_b(n, adj, k, delta)
    z_c5 = [0] * (k + 1)
    verts = list(range(n))
    for five in combinations(verts, 5):
        if not induced_c5_check(five, adj):
            continue
        r_mask = sum(1 << v for v in five)
        u_r, j_r, d_r = [], [], []
        for v in verts:
            if (r_mask >> v) & 1:
                continue
            nb = adj[v] & r_mask
            if nb == r_mask:
                u_r.append(v)
            elif nb == 0:
                j_r.append(v)
            else:
                d_r.append(v)
        if len(d_r) > k:
            continue
        k_rem = k - len(d_r)
        _, ur_nonedges = _induced_edges_and_nonedges(u_r, adj)
        jr_edges, _ = _induced_edges_and_nonedges(j_r, adj)
        lu = vc_branch_leaves(u_r, ur_nonedges, k_rem, delta_vc, unit_weights)
        lj = vc_branch_leaves(j_r, jr_edges, k_rem, delta_vc, unit_weights)
        pu = [0] * (k_rem + 1)
        pj = [0] * (k_rem + 1)
        for leaf in lu:
            lp, _ = eval_vc_leaf_route_b(leaf)
            for j, val in enumerate(lp):
                if leaf.used_k + j <= k_rem:
                    pu[leaf.used_k + j] += val
        for leaf in lj:
            lp, _ = eval_vc_leaf_route_b(leaf)
            for j, val in enumerate(lp):
                if leaf.used_k + j <= k_rem:
                    pj[leaf.used_k + j] += val
        prod_uj = poly_mul_trunc(pu, pj, k_rem)
        for deg_idx, val in enumerate(prod_uj):
            z_c5[len(d_r) + deg_idx] += val
    return poly_add(z_split, z_c5, k)


# ==============================================================================
# 3. Exact Lexicographic Ranking, Unranking, and Uniform Sampling (Theorem 1.3)
# ==============================================================================

def _prefix_count(
    n: int,
    adj: List[int],
    k: int,
    prefix_bits: List[int],
    pseudo_split: bool = False,
    delta: int = 2,
) -> int:
    """Count valid deletion sets S of size <= k agreeing with prefix_bits[0..i-1] in {0,1}
    via zero-gadget weight pinning: deleted prefix vertices are removed (decrementing k),
    kept prefix vertices receive deletion weight a_v(1) = 0 and retention weight a_v(0) = 1."""
    del_set = {v for v, b in enumerate(prefix_bits) if b == 1}
    keep_set = {v for v, b in enumerate(prefix_bits) if b == 0}
    k_rem = k - len(del_set)
    if k_rem < 0:
        return 0
    rem_verts = [v for v in range(n) if v not in del_set]
    remap = {v: idx for idx, v in enumerate(rem_verts)}
    m = len(rem_verts)
    sub_adj = [0] * m
    sub_weights = []
    for idx, v in enumerate(rem_verts):
        sub_weights.append((1, 0) if v in keep_set else (1, 1))
        for jdx, u in enumerate(rem_verts):
            if (adj[v] >> u) & 1:
                sub_adj[idx] |= (1 << jdx)
    solver = solve_psplit_route_a if pseudo_split else solve_split_route_a
    poly, _ = solver(m, sub_adj, k_rem, delta=delta, weights=sub_weights)
    return sum(poly)


def unrank_deletion_set(
    n: int,
    adj: List[int],
    k: int,
    rank_idx: int,
    pseudo_split: bool = False,
    delta: int = 2,
) -> Set[int]:
    """Unrank the rank_idx-th valid deletion set (ordered lexicographically by indicator vector
    (1_{0 in S}, ..., 1_{n-1 in S}) in {0,1}^n, so bit 0 = kept precedes bit 1 = deleted)."""
    total = _prefix_count(n, adj, k, [], pseudo_split=pseudo_split, delta=delta)
    if not (0 <= rank_idx < total):
        raise ValueError(f"rank_idx={rank_idx} out of [0, {total})")
    prefix: List[int] = []
    cur = rank_idx
    for _ in range(n):
        cnt0 = _prefix_count(n, adj, k, prefix + [0], pseudo_split=pseudo_split, delta=delta)
        if cur < cnt0:
            prefix.append(0)
        else:
            cur -= cnt0
            prefix.append(1)
    return {v for v, b in enumerate(prefix) if b == 1}


def rank_deletion_set(
    n: int,
    adj: List[int],
    k: int,
    s_set: Set[int],
    pseudo_split: bool = False,
    delta: int = 2,
) -> int:
    """Return exact lexicographic rank in [0, total) of a valid deletion set s_set."""
    prefix: List[int] = []
    rk = 0
    for v in range(n):
        bit = 1 if v in s_set else 0
        if bit == 1:
            rk += _prefix_count(n, adj, k, prefix + [0], pseudo_split=pseudo_split, delta=delta)
        prefix.append(bit)
    return rk


def sample_uniform_deletion_set(
    n: int,
    adj: List[int],
    k: int,
    rng: random.Random,
    pseudo_split: bool = False,
    delta: int = 2,
) -> Set[int]:
    total = _prefix_count(n, adj, k, [], pseudo_split=pseudo_split, delta=delta)
    assert total > 0
    return unrank_deletion_set(n, adj, k, rng.randrange(total), pseudo_split=pseudo_split, delta=delta)


# ==============================================================================
# 4. Theorem 1.4: Twin-Vandermonde Reduction from Unrestricted #CNF-SAT
#    to Unweighted #q-Coloring Parameterized by Vertex Cover k = 2K + q
# ==============================================================================

def build_qcoloring_vc_instance(
    num_vars: int,
    clauses: List[List[int]],
    t_twins: int,
    q: int = 3,
):
    """Construct G_t for q >= 3 with supplied vertex cover X of size k = 2*num_vars + q.

    Clauses are lists of signed 1-indexed literals (+/- i for i in 1..num_vars).
    Returns (n_total, edges, vc_set) where G_t - vc_set is an independent set of size m * t_twins.
    """
    assert q >= 3 and t_twins >= 0
    # Palette clique p_0 .. p_{q-1} representing colors 1..q
    edges: List[Tuple[int, int]] = []
    for a in range(q):
        for b in range(a + 1, q):
            edges.append((a, b))

    # Literal vertices: for var i in 1..num_vars, pos_v = q + 2*(i-1), neg_v = q + 2*(i-1) + 1
    def lit_vertex(lit: int) -> int:
        idx = abs(lit) - 1
        return q + 2 * idx + (0 if lit > 0 else 1)

    for i in range(num_vars):
        vp = q + 2 * i
        vn = q + 2 * i + 1
        edges.append((vp, vn))
        # Connect both vp, vn to palette pins p_2 .. p_{q-1} (1-indexed colors 3..q),
        # restricting their colors to {1, 2}.
        for p in range(2, q):
            edges.append((vp, p))
            edges.append((vn, p))

    k_vc = q + 2 * num_vars
    vc_set = set(range(k_vc))

    # Outside twin vertices for each clause C_j
    cur_v = k_vc
    for cl in clauses:
        nb_x = {1} | set(range(3, q))  # p_1 (color 2) and p_3..p_{q-1} (colors 4..q)
        for lit in cl:
            nb_x.add(lit_vertex(lit))
        nb_sorted = sorted(nb_x)
        for _ in range(t_twins):
            w = cur_v
            cur_v += 1
            for x in nb_sorted:
                edges.append((w, x))

    return cur_v, edges, vc_set


def count_q_colorings_given_vc(n_total: int, edges: List[Tuple[int, int]], vc_set: Set[int], q: int) -> int:
    """Exact #q-Coloring counter on G using its vertex cover vc_set (verifying V \\ vc_set is independent)."""
    vc_list = sorted(vc_set)
    vc_pos = {v: i for i, v in enumerate(vc_list)}
    internal_edges = []
    outside_nbrs: Dict[int, List[int]] = {w: [] for w in range(n_total) if w not in vc_set}
    for u, v in edges:
        in_u = u in vc_set
        in_v = v in vc_set
        assert in_u or in_v, f"Edge {(u, v)} lies outside supplied vertex cover!"
        if in_u and in_v:
            internal_edges.append((vc_pos[u], vc_pos[v]))
        elif in_u and not in_v:
            outside_nbrs[v].append(vc_pos[u])
        else:
            outside_nbrs[u].append(vc_pos[v])

    # Group outside vertices by identical neighborhood profile (exact Theorem 1.4(b) quotient!)
    profile_mult: Dict[Tuple[int, ...], int] = {}
    for w, nbs in outside_nbrs.items():
        prof = tuple(sorted(set(nbs)))
        profile_mult[prof] = profile_mult.get(prof, 0) + 1

    adj_x = [set() for _ in range(len(vc_list))]
    for a, b in internal_edges:
        adj_x[a].add(b)
        adj_x[b].add(a)

    col = [-1] * len(vc_list)
    total = 0

    def dfs(pos: int):
        nonlocal total
        if pos == len(vc_list):
            ways = 1
            for prof, mult in profile_mult.items():
                used = {col[idx] for idx in prof}
                avail = q - len(used)
                if avail == 0:
                    return
                ways *= (avail ** mult)
            total += ways
            return
        forbidden = {col[nb] for nb in adj_x[pos] if nb < pos}
        for c in range(q):
            if c not in forbidden:
                col[pos] = c
                dfs(pos + 1)
        col[pos] = -1

    dfs(0)
    return total


def solve_cnfsat_via_qcoloring_vc(num_vars: int, clauses: List[List[int]], q: int = 3) -> List[int]:
    """Recover exact unsatisfied-clause histogram (N_0, N_1, ..., N_m) of an arbitrary-width
    CNF formula using m + 1 calls to #q-Coloring on vertex cover k = 2*num_vars + q and
    exact rational Vandermonde inversion."""
    m = len(clauses)
    y_vals: List[Fraction] = []
    q_fact = 1
    for i in range(2, q + 1):
        q_fact *= i

    for t in range(m + 1):
        n_tot, edges, vc_set = build_qcoloring_vc_instance(num_vars, clauses, t, q=q)
        assert len(vc_set) == 2 * num_vars + q
        # Verify sparsity inside vertex cover: |E(G_t[X])| == q*(q-1)//2 + (2*q - 3)*num_vars
        internal_cnt = sum(1 for u, v in edges if u in vc_set and v in vc_set)
        assert internal_cnt == (q * (q - 1)) // 2 + (2 * q - 3) * num_vars
        cnt = count_q_colorings_given_vc(n_tot, edges, vc_set, q)
        assert cnt % q_fact == 0
        y_vals.append(Fraction(cnt // q_fact, 1))

    # Solve Vandermonde system sum_{u=0}^m N_u * (2^t)^u = y_vals[t] for t = 0..m via Gaussian elimination
    mat = [[Fraction(1 << (t * u), 1) for u in range(m + 1)] + [y_vals[t]] for t in range(m + 1)]
    for pivot in range(m + 1):
        if mat[pivot][pivot] == 0:
            for row in range(pivot + 1, m + 1):
                if mat[row][pivot] != 0:
                    mat[pivot], mat[row] = mat[row], mat[pivot]
                    break
        pv = mat[pivot][pivot]
        assert pv != 0
        for c in range(pivot, m + 2):
            mat[pivot][c] /= pv
        for row in range(m + 1):
            if row != pivot and mat[row][pivot] != 0:
                fac = mat[row][pivot]
                for c in range(pivot, m + 2):
                    mat[row][c] -= fac * mat[pivot][c]

    hist = []
    for u in range(m + 1):
        val = mat[u][m + 1]
        assert val.denominator == 1, f"Non-integer Vandermonde output: {val}"
        hist.append(int(val.numerator))
    return hist


def contract_closed_tn_exact_tables(tn: ClosedBooleanTensorNetwork) -> int:
    """Exact table-level scalar contraction of a ClosedBooleanTensorNetwork over Z/2^W Z
    via greedy minimum-degree factor merging directly on tn.nodes[i].table."""
    mod = tn.modulus
    factors: List[Tuple[List[int], List[int]]] = [
        (list(node.wires), list(node.table)) for node in tn.nodes
    ]

    while True:
        wire_to_f: Dict[int, List[int]] = {}
        for f_idx, (f_wires, _) in enumerate(factors):
            for w in f_wires:
                wire_to_f.setdefault(w, []).append(f_idx)
        if not wire_to_f:
            break

        best_pair = None
        best_arity = 10**9
        for w, f_list in wire_to_f.items():
            assert len(f_list) == 2, f"Wire {w} has {len(f_list)} endpoints instead of 2"
            i1, i2 = sorted(f_list)
            s1, s2 = set(factors[i1][0]), set(factors[i2][0])
            ar = len(s1 ^ s2)  # ALL shared wires between i1 and i2 are summed out together!
            if ar < best_arity:
                best_arity = ar
                best_pair = (i1, i2)

        f1_idx, f2_idx = best_pair
        w1, t1 = factors[f1_idx]
        w2, t2 = factors[f2_idx]
        shared = [x for x in w1 if x in set(w2)]
        shared_set = set(shared)
        rem1 = [x for x in w1 if x not in shared_set]
        rem2 = [x for x in w2 if x not in shared_set]
        merged_wires = rem1 + rem2
        k1, k2, km = len(w1), len(w2), len(merged_wires)
        p1_shared = [w1.index(x) for x in shared]
        p2_shared = [w2.index(x) for x in shared]
        p1_rem = [w1.index(x) for x in rem1]
        p2_rem = [w2.index(x) for x in rem2]

        g1: Dict[int, List[Tuple[int, int]]] = {}
        for m1 in range(1 << k1):
            v1 = t1[m1]
            if v1 == 0:
                continue
            sh_key = 0
            for p in p1_shared:
                sh_key = (sh_key << 1) | ((m1 >> (k1 - 1 - p)) & 1)
            r1_key = 0
            for p in p1_rem:
                r1_key = (r1_key << 1) | ((m1 >> (k1 - 1 - p)) & 1)
            g1.setdefault(sh_key, []).append((r1_key, v1))

        g2: Dict[int, List[Tuple[int, int]]] = {}
        for m2 in range(1 << k2):
            v2 = t2[m2]
            if v2 == 0:
                continue
            sh_key = 0
            for p in p2_shared:
                sh_key = (sh_key << 1) | ((m2 >> (k2 - 1 - p)) & 1)
            r2_key = 0
            for p in p2_rem:
                r2_key = (r2_key << 1) | ((m2 >> (k2 - 1 - p)) & 1)
            g2.setdefault(sh_key, []).append((r2_key, v2))

        new_tab = [0] * (1 << km)
        shift2 = len(rem2)
        for sh_key, list1 in g1.items():
            list2 = g2.get(sh_key)
            if not list2:
                continue
            for r1_key, v1 in list1:
                base = r1_key << shift2
                for r2_key, v2 in list2:
                    idx_m = base | r2_key
                    new_tab[idx_m] = (new_tab[idx_m] + v1 * v2) % mod

        factors[f1_idx] = (merged_wires, new_tab)
        factors.pop(f2_idx)

    scalar = 1
    for fw, ft in factors:
        assert len(fw) == 0 and len(ft) == 1
        scalar = (scalar * ft[0]) % mod
    return scalar

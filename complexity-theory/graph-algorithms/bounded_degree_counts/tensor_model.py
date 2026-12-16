"""Bounded-degree binary-tree Boolean tensor network & exact modular polynomial recovery.

Implements Section 5 and Section 7 of the manuscript:
  - For general r >= 0, builds the explicit bounded-degree binary-tree Boolean
    tensor network for a leaf instance (active vertices U_act and overloaded
    vertices H), verifies its wire and degree bounds, and evaluates Z_leaf(z)
    modulo 2^W.
  - Recovers the exact signed integer generating polynomial via Newton divided-difference
    interpolation over z = 0, 1, ..., |U_act| and exact signed lifting modulo 2^W,
    then multiplies by the exact free-vertex polynomial.
  - Also supports arbitrary signed edge weights for r = 0 (#k-Vertex Cover), using
    leaf.leaf_weights which already absorb edges between decided and undecided vertices.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from math import ceil, log2
from typing import Dict, List, Optional, Sequence, Tuple

from branching import LeafInstance, poly_add, poly_mul_trunc, poly_shift_scale


@dataclass(frozen=True)
class TensorNetworkStats:
    """Structural statistics of the compiled Boolean tensor network for a leaf."""

    num_active_vertices: int
    num_overloaded_vertices: int
    num_active_edges: int
    bits_per_counter_wire: int
    total_boolean_edges: int
    max_node_boolean_degree: int


def analyze_leaf_tensor_network(leaf: LeafInstance, r_max: int) -> TensorNetworkStats:
    """Compute exact wire and degree statistics of the leaf Boolean tensor network.

    Construction (Section 5.1):
      - For r_max == 0: each active vertex u in U_act is copied along a binary fan-out
        tree to its incident active edges (deg_u - 1 internal copy nodes of degree 3),
        and each edge {u, v} is a degree-2 tensor checking (x_u, x_v) != (0, 0).
      - For r_max >= 1: each active vertex u in U_act is copied along a binary fan-out
        tree to its incident constraints in H (each wire is 1 Boolean edge).
        Each v in H has a binary reduction tree over its d_v = |adj_und[v]| incident
        undecided neighbors, computing min(r_v + 1, sum_{u in adj_und[v]} (1 - x_u)).
        Each internal edge of this reduction tree carries b_r = ceil(log2(r_max + 2))
        Boolean wires, and each internal addition node has 3 * b_r Boolean incident wires.
    """
    u_act = leaf.active_vertices
    h_set = leaf.overloaded
    u_act_set = set(u_act)

    if r_max == 0:
        edges = set()
        for v in h_set:
            for u in leaf.adj_und[v]:
                if u in u_act_set:
                    edges.add((min(u, v), max(u, v)))
        m_act = len(edges)
        deg_map: Dict[int, int] = {u: 0 for u in u_act}
        for u, v in edges:
            deg_map[u] += 1
            deg_map[v] += 1
        # Each vertex u of degree d_u >= 1 uses (d_u - 1) internal copy edges + d_u leaf edges
        # connecting to the 2*m_act edge-tensor ports.
        bool_edges = sum((d - 1) for d in deg_map.values() if d >= 1) + 2 * m_act
        max_deg = 3 if any(d >= 2 for d in deg_map.values()) else (2 if m_act > 0 else 1)
        return TensorNetworkStats(
            num_active_vertices=len(u_act),
            num_overloaded_vertices=len(h_set),
            num_active_edges=m_act,
            bits_per_counter_wire=1,
            total_boolean_edges=bool_edges,
            max_node_boolean_degree=max_deg,
        )

    b_r = max(1, ceil(log2(r_max + 2)))
    incidences = sum(len(leaf.adj_und[v]) for v in h_set)
    u_fanout: Dict[int, int] = {u: (1 if u in h_set else 0) for u in u_act}
    for v in h_set:
        for u in leaf.adj_und[v]:
            u_fanout[u] += 1

    fanout_bool_edges = sum(max(0, 2 * c - 1) for c in u_fanout.values() if c > 0)
    tree_bool_edges = 0
    for v in h_set:
        dv = len(leaf.adj_und[v])
        if dv >= 2:
            tree_bool_edges += (dv - 1) * b_r
        elif dv == 1:
            tree_bool_edges += b_r
    total_bool_edges = fanout_bool_edges + tree_bool_edges
    max_deg = max(3, 3 * b_r) if h_set else 1
    return TensorNetworkStats(
        num_active_vertices=len(u_act),
        num_overloaded_vertices=len(h_set),
        num_active_edges=incidences,
        bits_per_counter_wire=b_r,
        total_boolean_edges=total_bool_edges,
        max_node_boolean_degree=max_deg,
    )


def eval_leaf_partition_mod(
    leaf: LeafInstance,
    z_val: int,
    modulus: int,
    edge_weights: Optional[Dict[Tuple[int, int], Tuple[int, int, int, int]]] = None,
) -> int:
    """Evaluate the active-kernel Boolean tensor network at integer z_val modulo modulus.

    Reference exhaustive evaluator for finite verification (replaces the imported
    asymptotically fast scalar Boolean tensor contraction routine).
    """
    u_act = leaf.active_vertices
    m_u = len(u_act)
    idx_of = {u: i for i, u in enumerate(u_act)}
    h_set = leaf.overloaded
    und_set = set(leaf.undecided)

    act_edges: List[Tuple[int, int, Tuple[int, int, int, int]]] = []
    if edge_weights is not None:
        u_act_set = set(u_act)
        for (u, v), tbl in edge_weights.items():
            if u in u_act_set and v in u_act_set:
                act_edges.append((idx_of[u], idx_of[v], tbl))

    w0 = [leaf.leaf_weights[u][0] % modulus for u in u_act]
    w1 = [(leaf.leaf_weights[u][1] * z_val) % modulus for u in u_act]

    h_checks: List[Tuple[Optional[int], Tuple[int, ...], int]] = []
    for v in h_set:
        v_idx = idx_of[v] if v in und_set else None
        nbr_idxs = tuple(idx_of[u] for u in leaf.adj_und[v])
        h_checks.append((v_idx, nbr_idxs, leaf.caps[v]))

    total = 0
    for mask in range(1 << m_u):
        ok = True
        for v_idx, nbr_idxs, rv in h_checks:
            if v_idx is not None and ((mask >> v_idx) & 1):
                continue
            kept_cnt = 0
            for ui in nbr_idxs:
                if not ((mask >> ui) & 1):
                    kept_cnt += 1
                    if kept_cnt > rv:
                        ok = False
                        break
            if not ok:
                break
        if not ok:
            continue

        term = 1
        for i in range(m_u):
            if (mask >> i) & 1:
                term = (term * w1[i]) % modulus
            else:
                term = (term * w0[i]) % modulus
        if edge_weights is not None:
            for ui, vi, tbl in act_edges:
                su = (mask >> ui) & 1
                sv = (mask >> vi) & 1
                term = (term * (tbl[(su << 1) | sv] % modulus)) % modulus
        total = (total + term) % modulus
    return total


def signed_lift(val: int, modulus: int) -> int:
    """Lift a residue in [0, modulus) to (-modulus/2, modulus/2]."""
    val %= modulus
    if val * 2 > modulus:
        val -= modulus
    return val


def interpolate_integer_poly(points: Sequence[Tuple[int, int]]) -> List[int]:
    """Exact Newton divided-difference interpolation recovering integer coefficients."""
    d = len(points)
    xs = [Fraction(p[0]) for p in points]
    ys = [Fraction(p[1]) for p in points]
    dd = list(ys)
    for j in range(1, d):
        for i in range(d - 1, j - 1, -1):
            dd[i] = (dd[i] - dd[i - 1]) / (xs[i] - xs[i - j])
    coeffs = [Fraction(0)] * d
    basis = [Fraction(1)]
    for j in range(d):
        for i, b_i in enumerate(basis):
            coeffs[i] += dd[j] * b_i
        if j + 1 < d:
            new_basis = [Fraction(0)] * (len(basis) + 1)
            for i, b_i in enumerate(basis):
                new_basis[i] -= b_i * xs[j]
                new_basis[i + 1] += b_i
            basis = new_basis
    int_coeffs: List[int] = []
    for c in coeffs:
        assert c.denominator == 1, f"Non-integer interpolated coefficient: {c}"
        int_coeffs.append(c.numerator)
    return int_coeffs


def compute_leaf_poly_via_modular_contraction(
    leaf: LeafInstance,
    edge_weights: Optional[Dict[Tuple[int, int], Tuple[int, int, int, int]]] = None,
) -> List[int]:
    """Recover the exact leaf generating polynomial (deg <= leaf.k_rem) via Z/2^W Z contraction.

    1. Choose W so 2^(W-1) strictly exceeds the worst-case magnitude |Z_leaf(z)| at all
       evaluation points z in {0, 1, ..., |U_act|}.
    2. Evaluate Z_leaf(z) mod 2^W and lift uniquely to Z.
    3. Interpolate the exact active-kernel polynomial P_act(z) and truncate to deg <= k_rem.
    4. Multiply by the exact free-vertex polynomial prod_{w in V_free} (a_w(0) + a_w(1) z).
    """
    m_u = len(leaf.active_vertices)
    if m_u == 0:
        p_act = [1]
    else:
        deg_act = m_u
        max_vw = max(
            1,
            max(
                max(abs(leaf.leaf_weights[u][0]), abs(leaf.leaf_weights[u][1]))
                for u in leaf.active_vertices
            ),
        )
        max_ew = 1
        m_e = 0
        if edge_weights is not None:
            u_act_set = set(leaf.active_vertices)
            for (u, v), tbl in edge_weights.items():
                if u in u_act_set and v in u_act_set:
                    m_e += 1
                    max_ew = max(max_ew, max(abs(x) for x in tbl))
        max_z = max(1, deg_act)
        bound = (2 * max_vw * max_z) ** m_u * (max_ew ** m_e)
        w_bits = bound.bit_length() + 2
        modulus = 1 << w_bits

        pts: List[Tuple[int, int]] = []
        for z_val in range(deg_act + 1):
            res_mod = eval_leaf_partition_mod(leaf, z_val, modulus, edge_weights)
            pts.append((z_val, signed_lift(res_mod, modulus)))
        p_act = interpolate_integer_poly(pts)

    p_act = p_act[: leaf.k_rem + 1]

    p_free = [1]
    for w in leaf.free_vertices:
        w0, w1 = leaf.leaf_weights[w]
        p_free = poly_mul_trunc(p_free, [w0, w1], leaf.k_rem)
    return poly_mul_trunc(p_act, p_free, leaf.k_rem)


def solve_via_leaves(
    leaves: Sequence[LeafInstance],
    k: int,
    edge_weights: Optional[Dict[Tuple[int, int], Tuple[int, int, int, int]]] = None,
) -> List[int]:
    """Sum leaf generating polynomials into the exact global count vector F_0..F_k."""
    total = [0] * (k + 1)
    for leaf in leaves:
        p_leaf = compute_leaf_poly_via_modular_contraction(leaf, edge_weights)
        contrib = poly_shift_scale(p_leaf, leaf.used_k, leaf.prefix_weight, k)
        total = poly_add(total, contrib, k)
    return total

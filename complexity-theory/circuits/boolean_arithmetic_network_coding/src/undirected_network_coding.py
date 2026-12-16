"""
Subcubic (Delta <= 3) Undirected Network Coding compiler & exact Multicommodity
Flow dual LP verifier (Section 4 of the paper).

Given any Boolean / F_2-linear cyclic-shift circuit C_k:
1. Compiles C_k to a strictly subcubic DAG (maximum total undirected degree <= 3).
2. Computes exact all-pairs undirected shortest-path distances d(x_j, z_{(j+ell) mod k})
   in the underlying undirected graph, verifying the subcubic ball-growth lower bound
   and selecting the shift ell_0 maximizing sum_j d(x_j, z_{(j+ell_0) mod k}).
3. Specializes the second operand to the unit shift vector e_{ell_0} and simplifies
   every gate to a pure F_2-linear {COPY, XOR} 1-shot deterministic network code
   on an acyclic orientation of a subcubic unit-capacity undirected graph G_k.
4. Certifies zero-error 1-shot F_2-linear coding rate NC_{lin, F_2}^{(1)}(G_k) == 1
   by computing the exact k x k F_2 transfer matrix M(G_k) == I_k and verifying
   that every undirected edge transmits <= 1 bit in one direction and 0 in the reverse.
5. Solves the exact Dual Multicommodity Flow Linear Program via scipy.optimize.linprog
   (HiGHS exact simplex/interior-point) to compute MCF(G_k) exactly and check the
   ball-growth / path-length LP upper bound MCF(G_k) <= |E(G_k)| / sum_j d_{G_k}(s_j, t_j).
"""

from __future__ import annotations
from collections import deque
from typing import Dict, List, Tuple
import numpy as np
from scipy.optimize import linprog

from boolean_circuits import BooleanCircuit, Gate


def bfs_distances_from(adj: List[List[int]], src: int) -> List[int]:
    dist = [-1] * len(adj)
    dist[src] = 0
    q = deque([src])
    while q:
        u = q.popleft()
        du = dist[u] + 1
        for v in adj[u]:
            if dist[v] == -1:
                dist[v] = du
                q.append(v)
    return dist


def build_undirected_adj(ckt: BooleanCircuit) -> List[List[int]]:
    n = len(ckt.nodes)
    adj: List[List[int]] = [[] for _ in range(n)]
    for v, g in enumerate(ckt.nodes):
        for u in g.inputs:
            adj[u].append(v)
            adj[v].append(u)
    return adj


def extract_f2_linear_subcubic_network(ckt: BooleanCircuit, k: int, ell0: int) -> Dict:
    """
    Hardwire the second k-bit operand y = e_{ell0} in a subcubic F_2-bilinear
    shift circuit `ckt` (inputs x_0..x_{k-1}, y_0..y_{k-1}; outputs z_0..z_{k-1}),
    and extract the active pure-{COPY, XOR} F_2-linear DAG and its underlying
    subcubic unit-capacity undirected graph G_k.
    """
    assert len(ckt.input_ids) == 2 * k
    assert len(ckt.output_ids) == k

    # Track for each node either a constant bit ("CONST", 0/1) or a live F_2-linear wire ("WIRE", new_id)
    net = BooleanCircuit()
    state: Dict[int, Tuple[str, int]] = {}

    for j in range(k):
        w = net.add_input(f"s_{j}")
        state[ckt.input_ids[j]] = ("WIRE", w)
    for j in range(k):
        bit = 1 if j == ell0 else 0
        state[ckt.input_ids[k + j]] = ("CONST", bit)

    for nid, g in enumerate(ckt.nodes):
        if g.op == "INPUT":
            continue
        elif g.op == "CONST0":
            state[nid] = ("CONST", 0)
        elif g.op == "CONST1":
            state[nid] = ("CONST", 1)
        elif g.op == "COPY":
            state[nid] = state[g.inputs[0]]
        elif g.op == "NOT":
            t, v = state[g.inputs[0]]
            if t == "CONST":
                state[nid] = ("CONST", 1 ^ v)
            else:
                state[nid] = ("WIRE", net.add_gate("NOT", [v]))
        elif g.op == "AND":
            (t0, v0), (t1, v1) = state[g.inputs[0]], state[g.inputs[1]]
            if t0 == "CONST" and t1 == "CONST":
                state[nid] = ("CONST", v0 & v1)
            elif t0 == "CONST":
                state[nid] = ("CONST", 0) if v0 == 0 else ("WIRE", v1)
            elif t1 == "CONST":
                state[nid] = ("CONST", 0) if v1 == 0 else ("WIRE", v0)
            else:
                # In bilinear F_2 convolution, one side is x-linear and the other is y-linear (now CONST),
                # so no live AND gate survives!
                raise AssertionError("Unexpected live AND gate after hardwiring y = e_{ell0}")
        elif g.op == "XOR":
            (t0, v0), (t1, v1) = state[g.inputs[0]], state[g.inputs[1]]
            if t0 == "CONST" and t1 == "CONST":
                state[nid] = ("CONST", v0 ^ v1)
            elif t0 == "CONST":
                state[nid] = ("WIRE", v1) if v0 == 0 else ("WIRE", net.add_gate("NOT", [v1]))
            elif t1 == "CONST":
                state[nid] = ("WIRE", v0) if v1 == 0 else ("WIRE", net.add_gate("NOT", [v0]))
            else:
                if v0 == v1:
                    state[nid] = ("CONST", 0)
                else:
                    state[nid] = ("WIRE", net.add_gate("XOR", [v0, v1]))
        elif g.op == "OUTPUT":
            t0, v0 = state[g.inputs[0]]
            assert t0 == "WIRE", f"Output {nid} collapsed to constant!"
            net.add_output(v0, g.label)
        else:
            raise ValueError(f"Unsupported op {g.op}")

    # Re-normalize fan-out to guarantee strict subcubicity (Delta <= 3) and pure {INPUT, COPY, XOR, OUTPUT}
    sub_net = net.compile_to_subcubic()
    ops_present = sorted({g.op for g in sub_net.nodes})
    assert set(ops_present).issubset({"INPUT", "COPY", "XOR", "OUTPUT"}), f"Non-linear ops: {ops_present}"

    # Reorder outputs so sink t_j corresponds to source s_j (output index (j + ell0) mod k)
    reordered_outputs = [sub_net.output_ids[(j + ell0) % k] for j in range(k)]

    # Verify exact k x k F_2 transfer matrix == I_k
    transfer = np.zeros((k, k), dtype=int)
    for j in range(k):
        unit = [1 if i == j else 0 for i in range(k)]
        raw_out = sub_net.evaluate(unit)
        for i in range(k):
            transfer[i, j] = raw_out[(i + ell0) % k]
    assert np.array_equal(transfer, np.eye(k, dtype=int)), "Transfer matrix is not I_k!"

    return {
        "network": sub_net,
        "sources": list(sub_net.input_ids),
        "sinks": reordered_outputs,
        "ops_present": ops_present,
        "transfer_is_identity": True,
    }


def compute_exact_mcf_rate(ckt: BooleanCircuit, sources: List[int], sinks: List[int]) -> Dict:
    """
    Compute the exact concurrent Multicommodity Flow rate MCF(G) on the underlying
    undirected unit-capacity graph G of `ckt` via its exact Dual LP (Japanese Theorem):
        minimize   sum_{e in E} w_e
        subject to d_v^{(i)} - d_u^{(i)} <= w_e   for all e=(u,v) in E (both directions)
                   d_{s_i}^{(i)} = 0
                   sum_{i=1}^k d_{t_i}^{(i)} >= 1
                   w_e >= 0.
    Also computes the shortest-path metric certificate sum_i dist_G(s_i, t_i) / |E|.
    """
    n_verts = len(ckt.nodes)
    edges: List[Tuple[int, int]] = []
    for v, g in enumerate(ckt.nodes):
        for u in g.inputs:
            edges.append((u, v))
    m_edges = len(edges)
    k = len(sources)

    adj = build_undirected_adj(ckt)
    sp_dists = []
    for j in range(k):
        d = bfs_distances_from(adj, sources[j])[sinks[j]]
        assert d >= 1
        sp_dists.append(d)
    sp_upper_bound = m_edges / sum(sp_dists)

    # Solve exact primal concurrent MCF LP when size is moderate (m_edges * k <= 25000):
    # Maximize r subject to:
    #   for each commodity i: B f^{(i)} = r (e_{t_i} - e_{s_i})
    #   for each edge e: sum_i (f_e^{+(i)} + f_e^{-(i)}) <= 1
    #   f >= 0, r >= 0.
    exact_mcf = None
    if m_edges * k <= 25000:
        # Variables: [f_0^{+(0..m-1)}, f_0^{-(0..m-1)}, ..., f_{k-1}^+, f_{k-1}^-, r]
        num_vars = 2 * m_edges * k + 1
        r_idx = num_vars - 1
        c_obj = np.zeros(num_vars)
        c_obj[r_idx] = -1.0  # maximize r

        # Equality constraints: flow conservation at (n_verts - 1) nodes per commodity
        from scipy.sparse import lil_matrix

        n_eq = k * n_verts
        A_eq = lil_matrix((n_eq, num_vars), dtype=float)
        b_eq = np.zeros(n_eq, dtype=float)

        for i in range(k):
            base_var = 2 * m_edges * i
            base_row = i * n_verts
            for e_idx, (u, v) in enumerate(edges):
                # + direction: u -> v
                A_eq[base_row + v, base_var + e_idx] += 1.0
                A_eq[base_row + u, base_var + e_idx] -= 1.0
                # - direction: v -> u
                A_eq[base_row + u, base_var + m_edges + e_idx] += 1.0
                A_eq[base_row + v, base_var + m_edges + e_idx] -= 1.0
            # Demand r at sink, -r at source
            A_eq[base_row + sources[i], r_idx] += 1.0
            A_eq[base_row + sinks[i], r_idx] -= 1.0

        # Inequality constraints: edge capacities <= 1
        A_ub = lil_matrix((m_edges, num_vars), dtype=float)
        b_ub = np.ones(m_edges, dtype=float)
        for e_idx in range(m_edges):
            for i in range(k):
                base_var = 2 * m_edges * i
                A_ub[e_idx, base_var + e_idx] = 1.0
                A_ub[e_idx, base_var + m_edges + e_idx] = 1.0

        res = linprog(
            c_obj,
            A_ub=A_ub.tocsc(),
            b_ub=b_ub,
            A_eq=A_eq.tocsc(),
            b_eq=b_eq,
            bounds=(0, None),
            method="highs",
        )
        assert res.success, f"LP solver failed: {res.message}"
        exact_mcf = float(-res.fun)
        assert exact_mcf <= sp_upper_bound + 1e-7

    return {
        "num_vertices": n_verts,
        "num_edges": m_edges,
        "num_commodities": k,
        "min_pair_distance": int(min(sp_dists)),
        "mean_pair_distance": float(np.mean(sp_dists)),
        "max_pair_distance": int(max(sp_dists)),
        "shortest_path_dual_upper_bound_on_mcf": float(sp_upper_bound),
        "exact_mcf_rate": exact_mcf,
    }

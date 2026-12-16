"""Exact disjoint truncated-neighborhood branching for #k-Bounded-Degree-r Deletion.

Implements the exact disjoint reduction from Section 3 and active-kernel /
free-vertex factoring from Section 4 of the manuscript:
  "Deterministic Subexponential Exact Counting of Vertex Covers and
   Bounded-Degree Deletion Sets in Polynomial Space".

Every feasible deletion set S of size <= k belongs to a unique leaf branch.
"""

from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations
from typing import Dict, List, Optional, Sequence, Set, Tuple


def poly_mul_trunc(a: Sequence[int], b: Sequence[int], max_deg: int) -> List[int]:
    """Multiply two integer polynomials, truncated to degree <= max_deg."""
    res = [0] * (min(max_deg, len(a) + len(b) - 2) + 1)
    for i, ai in enumerate(a):
        if ai == 0 or i > max_deg:
            continue
        limit = min(len(b) - 1, max_deg - i)
        for j in range(limit + 1):
            bj = b[j]
            if bj:
                res[i + j] += ai * bj
    return res


def poly_add(a: Sequence[int], b: Sequence[int], max_deg: int) -> List[int]:
    """Add two integer polynomials, truncated to degree <= max_deg."""
    length = min(max_deg + 1, max(len(a), len(b)))
    res = [0] * length
    for i in range(min(length, len(a))):
        res[i] += a[i]
    for i in range(min(length, len(b))):
        res[i] += b[i]
    return res


def poly_shift_scale(a: Sequence[int], shift: int, scale: int, max_deg: int) -> List[int]:
    """Return scale * z^shift * a(z) truncated to degree <= max_deg."""
    if scale == 0 or shift > max_deg:
        return [0] * (max_deg + 1)
    res = [0] * (max_deg + 1)
    for i, ai in enumerate(a):
        if i + shift <= max_deg:
            res[i + shift] = ai * scale
    return res


@dataclass(frozen=True)
class LeafInstance:
    """A reduced leaf subproblem produced by disjoint branching.

    Attributes:
        k_rem: Remaining deletion budget.
        used_k: Number of vertices already committed to S along this branch.
        prefix_weight: Product of weights of all already-decided vertices/edges.
        undecided: Sorted tuple of remaining undecided vertices.
        locked_kept: Sorted tuple of remaining locked-kept vertices that are overloaded.
        caps: Remaining degree cap r_v >= 0 for each v in undecided union locked_kept.
        adj_und: For each v in undecided union locked_kept, sorted tuple of undecided neighbors.
        leaf_weights: Effective unary vertex weights (a_u(0), a_u(1)) for each u in undecided,
            already absorbing any incident edge weights to decided vertices (for r = 0).
        free_vertices: Sorted tuple of undecided vertices outside N_und[H] (unconstrained).
        active_vertices: Sorted tuple of undecided vertices inside N_und[H].
        overloaded: Sorted tuple of overloaded vertices H (undecided or locked_kept).
        forced_deleted: Tuple of vertices committed to S on this branch (for disjointness audit).
        forced_kept: Tuple of vertices committed to remain on this branch (for disjointness audit).
    """

    k_rem: int
    used_k: int
    prefix_weight: int
    undecided: Tuple[int, ...]
    locked_kept: Tuple[int, ...]
    caps: Dict[int, int]
    adj_und: Dict[int, Tuple[int, ...]]
    leaf_weights: Dict[int, Tuple[int, int]]
    free_vertices: Tuple[int, ...]
    active_vertices: Tuple[int, ...]
    overloaded: Tuple[int, ...]
    forced_deleted: Tuple[int, ...]
    forced_kept: Tuple[int, ...]


def normalize_graph(
    n: int, edges: Sequence[Tuple[int, int]]
) -> List[Set[int]]:
    """Build simple undirected adjacency sets on vertices 0..n-1."""
    adj: List[Set[int]] = [set() for _ in range(n)]
    for u, v in edges:
        if u == v:
            raise ValueError("Self-loops are not allowed in simple graphs.")
        if not (0 <= u < n and 0 <= v < n):
            raise ValueError(f"Edge ({u}, {v}) out of range for n={n}.")
        adj[u].add(v)
        adj[v].add(u)
    return adj


def brute_force_counts(
    n: int,
    edges: Sequence[Tuple[int, int]],
    caps: Sequence[int],
    k: int,
    weights: Optional[Sequence[Tuple[int, int]]] = None,
    edge_weights: Optional[Dict[Tuple[int, int], Tuple[int, int, int, int]]] = None,
) -> List[int]:
    """Exact brute-force enumeration of all valid deletion sets of size 0..k.

    weights[v] = (a_v(0), a_v(1)), where 0 = kept, 1 = deleted.
    edge_weights[(u, v)] = (b00, b01, b10, b11) for u < v, where first bit is state of u.
    """
    adj = normalize_graph(n, edges)
    if weights is None:
        weights = [(1, 1)] * n
    norm_edges = sorted({(min(u, v), max(u, v)) for u, v in edges})
    res = [0] * (k + 1)
    for mask in range(1 << n):
        sz = mask.bit_count()
        if sz > k:
            continue
        valid = True
        for v in range(n):
            if (mask >> v) & 1:
                continue
            deg_kept = sum(1 for u in adj[v] if not ((mask >> u) & 1))
            if deg_kept > caps[v]:
                valid = False
                break
        if not valid:
            continue
        w = 1
        for v in range(n):
            s_v = (mask >> v) & 1
            w *= weights[v][s_v]
        if edge_weights is not None:
            for u, v in norm_edges:
                su = (mask >> u) & 1
                sv = (mask >> v) & 1
                idx = (su << 1) | sv
                w *= edge_weights[(u, v)][idx]
        res[sz] += w
    return res


def generate_leaves(
    n: int,
    edges: Sequence[Tuple[int, int]],
    caps: Sequence[int],
    k: int,
    delta: int,
    weights: Optional[Sequence[Tuple[int, int]]] = None,
    edge_weights: Optional[Dict[Tuple[int, int], Tuple[int, int, int, int]]] = None,
) -> List[LeafInstance]:
    """Run exact disjoint truncated-neighborhood branching and return all valid leaves.

    When edge_weights is provided, caps must be all zero (r = 0, weighted #k-Vertex Cover)
    and edge_weights[(u, v)][0] must be 0 (forbidding (0, 0) on every edge).
    """
    if delta < 2:
        raise ValueError("delta must be at least 2.")
    adj_orig = normalize_graph(n, edges)
    if weights is None:
        weights = [(1, 1)] * n
    r_max = max(caps) if caps else 0
    if edge_weights is not None:
        if r_max != 0:
            raise ValueError("Non-unit edge_weights are supported only for r = 0 (#k-Vertex Cover).")
        for (u, v), tbl in edge_weights.items():
            if tbl[0] != 0:
                raise ValueError("For #k-Vertex Cover, b_e(0, 0) must be 0.")

    def get_ew(u: int, v: int, su: int, sv: int) -> int:
        if edge_weights is None:
            return 1
        if u < v:
            return edge_weights[(u, v)][(su << 1) | sv]
        return edge_weights[(v, u)][(sv << 1) | su]

    leaves: List[LeafInstance] = []

    def propagate_and_branch(
        undecided: Set[int],
        locked_kept: Set[int],
        rem_caps: Dict[int, int],
        loc_w: Dict[int, Tuple[int, int]],
        k_rem: int,
        used_k: int,
        prefix_weight: int,
        forced_del: Set[int],
        forced_kept: Set[int],
    ) -> None:
        if k_rem < 0 or prefix_weight == 0:
            return

        und = set(undecided)
        lk = set(locked_kept)
        rc = dict(rem_caps)
        lw = dict(loc_w)
        fd = set(forced_del)
        fk = set(forced_kept)
        pw = prefix_weight
        kr = k_rem
        uk = used_k

        def commit_delete(v: int) -> bool:
            nonlocal pw, kr, uk
            if v in fk:
                return False
            if v in fd:
                return True
            und.remove(v)
            fd.add(v)
            kr -= 1
            uk += 1
            pw *= lw[v][1]
            if edge_weights is not None:
                # Absorb edge weights from v (now state 1) to all still-undecided neighbors.
                for u in adj_orig[v]:
                    if u in und:
                        w0, w1 = lw[u]
                        lw[u] = (w0 * get_ew(v, u, 1, 0), w1 * get_ew(v, u, 1, 1))
            return kr >= 0 and pw != 0

        def commit_keep(v: int) -> bool:
            nonlocal pw
            if v in fd:
                return False
            if v in fk:
                return True
            und.remove(v)
            fk.add(v)
            lk.add(v)
            pw *= lw[v][0]
            if pw == 0:
                return False
            if edge_weights is not None:
                # Absorb edge weights from v (now state 0) to all still-undecided neighbors.
                for u in adj_orig[v]:
                    if u in und:
                        w0, w1 = lw[u]
                        lw[u] = (w0 * get_ew(v, u, 0, 0), w1 * get_ew(v, u, 0, 1))
            # Decrement remaining caps of all kept or undecided neighbors of v.
            for u in adj_orig[v]:
                if u in und or u in lk:
                    rc[u] -= 1
            return True

        # Deterministic propagation loop (Rule 0 + cap-violation forcing + safe locked_kept removal).
        changed = True
        while changed:
            changed = False
            # 1. Check locked_kept violations or safe removals.
            for v in sorted(lk):
                if rc[v] < 0:
                    return
                und_deg = sum(1 for u in adj_orig[v] if u in und)
                if und_deg <= rc[v]:
                    lk.remove(v)
                    changed = True
                elif und_deg > kr + rc[v]:
                    return
            # 2. Check undecided vertices forced into S (rc[v] < 0 or deg_und > kr + rc[v]).
            for v in sorted(und):
                if rc[v] < 0:
                    if not commit_delete(v):
                        return
                    changed = True
                    break
                und_deg = sum(1 for u in adj_orig[v] if u in und)
                if und_deg > kr + rc[v]:
                    if not commit_delete(v):
                        return
                    changed = True
                    break

        # Find a branching vertex v in (lk union und) with deg_und(v) >= delta + rc[v].
        branch_v: Optional[int] = None
        branch_is_locked = False
        for v in sorted(lk):
            und_nbrs = [u for u in sorted(adj_orig[v]) if u in und]
            if len(und_nbrs) >= delta + rc[v]:
                branch_v = v
                branch_is_locked = True
                break
        if branch_v is None:
            for v in sorted(und):
                und_nbrs = [u for u in sorted(adj_orig[v]) if u in und]
                if len(und_nbrs) >= delta + rc[v]:
                    branch_v = v
                    branch_is_locked = False
                    break

        if branch_v is not None:
            und_nbrs = [u for u in sorted(adj_orig[branch_v]) if u in und]
            rv = rc[branch_v]
            # Truncated neighborhood N_0 of size EXACTLY delta + rv.
            n0 = und_nbrs[: delta + rv]

            # Branch 1: branch_v in S (only if branch_v is undecided).
            if not branch_is_locked:
                und1 = set(und)
                lk1 = set(lk)
                rc1 = dict(rc)
                lw1 = dict(lw)
                fd1 = set(fd)
                fk1 = set(fk)
                und1.remove(branch_v)
                fd1.add(branch_v)
                pw1 = pw * lw1[branch_v][1]
                if edge_weights is not None:
                    for u in adj_orig[branch_v]:
                        if u in und1:
                            w0, w1 = lw1[u]
                            lw1[u] = (
                                w0 * get_ew(branch_v, u, 1, 0),
                                w1 * get_ew(branch_v, u, 1, 1),
                            )
                propagate_and_branch(und1, lk1, rc1, lw1, kr - 1, uk + 1, pw1, fd1, fk1)

            # Branch 2(A): branch_v not in S, and (N_0 \ S) = A for each A subseteq N_0, |A| <= rv.
            for size_a in range(rv + 1):
                for a_tuple in combinations(n0, size_a):
                    a_set = set(a_tuple)
                    del_set = [u for u in n0 if u not in a_set]
                    if len(del_set) > kr:
                        continue
                    und2 = set(und)
                    lk2 = set(lk)
                    rc2 = dict(rc)
                    lw2 = dict(lw)
                    fd2 = set(fd)
                    fk2 = set(fk)
                    pw2 = pw
                    kr2 = kr
                    uk2 = uk

                    # Commit branch_v as kept if not already locked_kept.
                    if not branch_is_locked:
                        und2.remove(branch_v)
                        fk2.add(branch_v)
                        lk2.add(branch_v)
                        pw2 *= lw2[branch_v][0]
                        if edge_weights is not None:
                            for u in adj_orig[branch_v]:
                                if u in und2:
                                    w0, w1 = lw2[u]
                                    lw2[u] = (
                                        w0 * get_ew(branch_v, u, 0, 0),
                                        w1 * get_ew(branch_v, u, 0, 1),
                                    )
                        for u in adj_orig[branch_v]:
                            if u in und2 or u in lk2:
                                rc2[u] -= 1

                    # Commit all u in N_0 \ A as deleted.
                    for u in del_set:
                        und2.remove(u)
                        fd2.add(u)
                        kr2 -= 1
                        uk2 += 1
                        pw2 *= lw2[u][1]
                        if edge_weights is not None:
                            for w in adj_orig[u]:
                                if w in und2:
                                    w0, w1 = lw2[w]
                                    lw2[w] = (
                                        w0 * get_ew(u, w, 1, 0),
                                        w1 * get_ew(u, w, 1, 1),
                                    )

                    # Commit all u in A as kept (locked_kept).
                    for u in a_tuple:
                        und2.remove(u)
                        fk2.add(u)
                        lk2.add(u)
                        pw2 *= lw2[u][0]
                        if edge_weights is not None:
                            for w in adj_orig[u]:
                                if w in und2:
                                    w0, w1 = lw2[w]
                                    lw2[w] = (
                                        w0 * get_ew(u, w, 0, 0),
                                        w1 * get_ew(u, w, 0, 1),
                                    )
                        for w in adj_orig[u]:
                            if w in und2 or w in lk2:
                                rc2[w] -= 1

                    if kr2 >= 0 and pw2 != 0:
                        propagate_and_branch(und2, lk2, rc2, lw2, kr2, uk2, pw2, fd2, fk2)
            return

        # Leaf reached: every v in (lk union und) has deg_und(v) < delta + rc[v].
        adj_und_leaf: Dict[int, Tuple[int, ...]] = {}
        overloaded: List[int] = []
        for v in sorted(und | lk):
            nbrs = tuple(sorted(u for u in adj_orig[v] if u in und))
            adj_und_leaf[v] = nbrs
            if len(nbrs) > rc[v]:
                overloaded.append(v)

        # Kernel-size pruning: each u in S_rem hits at most (delta + r_max) overloaded vertices.
        if len(overloaded) > kr * (delta + r_max):
            return
        # Lemma 4.1 counts ordered overloaded-to-undecided incidences.
        # A feasible deletion set pays for either deleted endpoint,
        # leaving at most r_max surviving neighbors per kept center.
        incidence_count = sum(len(adj_und_leaf[v]) for v in overloaded)
        if incidence_count > (r_max + 2) * kr * (delta + r_max):
            return

        active_set: Set[int] = set()
        for v in overloaded:
            if v in und:
                active_set.add(v)
            for u in adj_und_leaf[v]:
                active_set.add(u)

        # For r = 0, every active edge must be covered by S_rem, and each vertex has deg <= delta - 1.
        if r_max == 0:
            m_act = incidence_count // 2
            if m_act > kr * (delta - 1):
                return

        free_verts = tuple(sorted(und - active_set))
        active_verts = tuple(sorted(active_set))

        leaves.append(
            LeafInstance(
                k_rem=kr,
                used_k=uk,
                prefix_weight=pw,
                undecided=tuple(sorted(und)),
                locked_kept=tuple(sorted(lk)),
                caps={v: rc[v] for v in (und | lk)},
                adj_und=adj_und_leaf,
                leaf_weights={u: lw[u] for u in und},
                free_vertices=free_verts,
                active_vertices=active_verts,
                overloaded=tuple(overloaded),
                forced_deleted=tuple(sorted(fd)),
                forced_kept=tuple(sorted(fk)),
            )
        )

    init_und = set(range(n))
    init_caps = {v: caps[v] for v in range(n)}
    init_lw = {v: weights[v] for v in range(n)}
    propagate_and_branch(init_und, set(), init_caps, init_lw, k, 0, 1, set(), set())
    return leaves

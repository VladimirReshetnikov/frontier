"""Disjoint degree-Delta branching for #k-Vertex Cover (Q-sum and C5-core sum)
and Disjoint Cross-Side Move + Modulator-Eligibility branching for Z_P(G; z)."""

from dataclasses import dataclass
from typing import Dict, List, Optional, Set, Tuple

from identities import greedy_split_modulator


def poly_add(a: List[int], b: List[int], max_deg: int) -> List[int]:
    out = [0] * (max_deg + 1)
    for i in range(min(len(a), max_deg + 1)):
        out[i] += a[i]
    for i in range(min(len(b), max_deg + 1)):
        out[i] += b[i]
    return out


def poly_sub(a: List[int], b: List[int], max_deg: int) -> List[int]:
    out = [0] * (max_deg + 1)
    for i in range(min(len(a), max_deg + 1)):
        out[i] += a[i]
    for i in range(min(len(b), max_deg + 1)):
        out[i] -= b[i]
    return out


def poly_mul_trunc(a: List[int], b: List[int], max_deg: int) -> List[int]:
    out = [0] * (max_deg + 1)
    for i, ai in enumerate(a):
        if ai == 0 or i > max_deg:
            continue
        lim = min(len(b) - 1, max_deg - i)
        for j in range(lim + 1):
            out[i + j] += ai * b[j]
    return out


def free_product_poly(free_verts: List[int], weights: List[Tuple[int, int]], max_deg: int) -> List[int]:
    """Compute prod_{u in free_verts} (a_u(0) + a_u(1) z) mod z^{max_deg + 1}."""
    poly = [0] * (max_deg + 1)
    poly[0] = 1
    for u in free_verts:
        a0, a1 = weights[u]
        poly = poly_mul_trunc(poly, [a0, a1], max_deg)
    return poly


@dataclass
class VCLeafKernel:
    """Leaf kernel produced by disjoint degree-Delta branching for #k-Vertex Cover."""
    u_act: List[int]
    edges_act: List[Tuple[int, int]]
    free_verts: List[int]
    k_rem: int
    used_k: int
    weight_prefix: int
    fixed_deleted: Set[int]
    fixed_kept: Set[int]


def vc_branch_leaves(
    verts: List[int],
    edges_sub: List[Tuple[int, int]],
    k_max: int,
    delta: int,
    weights: List[Tuple[int, int]],
) -> List[VCLeafKernel]:
    """Disjoint degree-Delta branching for #k-Vertex Cover on F = (verts, edges_sub).

    Every valid vertex cover T subseteq verts of size <= k_max with nonzero prefix weight
    matches a unique leaf kernel, where every active vertex has degree <= delta - 1,
    |edges_act| <= k_rem * (delta - 1), and |u_act| <= 2 * k_rem * (delta - 1).
    """
    assert delta >= 2
    nbrs: Dict[int, Set[int]] = {v: set() for v in verts}
    for u, v in edges_sub:
        if u != v and u in nbrs and v in nbrs:
            nbrs[u].add(v)
            nbrs[v].add(u)

    leaves: List[VCLeafKernel] = []

    def rec(rem_set: Set[int], k_rem: int, used_k: int, w_pref: int, f_del: Set[int], f_keep: Set[int]):
        if k_rem < 0 or w_pref == 0:
            return
        # Pick canonically smallest vertex of degree >= delta in F[rem_set]
        pivot = None
        pivot_nb: List[int] = []
        for v in sorted(rem_set):
            nb = sorted(u for u in nbrs[v] if u in rem_set)
            if len(nb) >= delta:
                pivot = v
                pivot_nb = nb
                break

        if pivot is None:
            # Leaf reached: extract active vs isolated free vertices and check edge cap
            edges_act: List[Tuple[int, int]] = []
            u_act_set: Set[int] = set()
            for v in sorted(rem_set):
                for u in sorted(nbrs[v]):
                    if u in rem_set and v < u:
                        edges_act.append((v, u))
                        u_act_set.add(v)
                        u_act_set.add(u)
            if len(edges_act) > k_rem * (delta - 1):
                # Impossible to cover > k_rem * (delta - 1) edges with <= k_rem vertices of deg <= delta - 1
                return
            u_act = sorted(u_act_set)
            free_verts = sorted(v for v in rem_set if v not in u_act_set)
            assert len(u_act) <= 2 * k_rem * (delta - 1)
            leaves.append(
                VCLeafKernel(
                    u_act=u_act,
                    edges_act=edges_act,
                    free_verts=free_verts,
                    k_rem=k_rem,
                    used_k=used_k,
                    weight_prefix=w_pref,
                    fixed_deleted=set(f_del),
                    fixed_kept=set(f_keep),
                )
            )
            return

        # Branch 1: pivot in vertex cover (deleted)
        rec(
            rem_set - {pivot},
            k_rem - 1,
            used_k + 1,
            w_pref * weights[pivot][1],
            f_del | {pivot},
            f_keep,
        )

        # Branch 2: pivot NOT in vertex cover (kept) -> all pivot_nb forced into vertex cover
        d = len(pivot_nb)
        if k_rem >= d:
            w2 = w_pref * weights[pivot][0]
            for u in pivot_nb:
                w2 *= weights[u][1]
            rec(
                rem_set - ({pivot} | set(pivot_nb)),
                k_rem - d,
                used_k + d,
                w2,
                f_del | set(pivot_nb),
                f_keep | {pivot},
            )

    rec(set(verts), k_max, 0, 1, set(), set())
    return leaves


@dataclass
class PSumLeafKernel:
    """Leaf kernel produced by Cross-Side Move + Modulator-Eligibility branching for Z_P(G; z)."""
    c_move: Optional[int]
    i_move: Optional[int]
    m_rem: List[int]
    e_c: Dict[int, int]
    e_i: Dict[int, int]
    c_act: List[int]
    i_act: List[int]
    # Active conflicts:
    #   mc_conflicts: (x in m_rem with e_c=1, v in c_act) where xv not in E(G)
    #   mm_c_conflicts: (x < y in m_rem with e_c=1) where xy not in E(G)
    #   mi_conflicts: (x in m_rem with e_i=1, w in i_act) where xw in E(G)
    #   mm_i_conflicts: (x < y in m_rem with e_i=1) where xy in E(G)
    mc_conflicts: List[Tuple[int, int]]
    mm_c_conflicts: List[Tuple[int, int]]
    mi_conflicts: List[Tuple[int, int]]
    mm_i_conflicts: List[Tuple[int, int]]
    free_verts: List[int]  # (C_rem \ C_act) U (I_rem \ I_act)
    k_rem: int
    used_k: int
    weight_prefix: int
    # Exact partition constraints accumulated along root-to-leaf path for disjointness checking:
    fixed_S: Set[int]
    fixed_C: Set[int]
    fixed_I: Set[int]
    forbid_C: Set[int]
    forbid_I: Set[int]


def p_sum_branch_leaves(
    n: int,
    adj: List[int],
    k_max: int,
    delta: int,
    weights: List[Tuple[int, int]],
) -> Tuple[bool, List[PSumLeafKernel], Tuple[List[int], List[int], List[int]]]:
    """Disjoint Cross-Side Move + Modulator-Eligibility branching for Z_P(G; z).

    Returns (feasible, leaves, (M0, C0, I0)).
    """
    assert delta >= 1
    ok, m0, c0, i0 = greedy_split_modulator(n, adj, k_max)
    if not ok:
        return False, [], ([], [], [])

    leaves: List[PSumLeafKernel] = []
    c_choices: List[Optional[int]] = [None] + list(c0)
    i_choices: List[Optional[int]] = [None] + list(i0)

    for c_mv in c_choices:
        for i_mv in i_choices:
            w_pref = 1
            used_k = 0
            k_rem = k_max
            fixed_S: Set[int] = set()
            fixed_C: Set[int] = set()
            fixed_I: Set[int] = set()
            forbid_C: Set[int] = set()
            forbid_I: Set[int] = set()

            c_rem = set(c0)
            i_rem = set(i0)
            e_c = {x: 1 for x in m0}
            e_i = {x: 1 for x in m0}

            if c_mv is not None:
                c_rem.remove(c_mv)
                fixed_I.add(c_mv)
                w_pref *= weights[c_mv][0]
            # Every vertex in c_rem is forbidden from I (as C0 cap I == {c_mv} or empty)
            forbid_I |= set(c_rem)

            if i_mv is not None:
                i_rem.remove(i_mv)
                fixed_C.add(i_mv)
                w_pref *= weights[i_mv][0]
            # Every vertex in i_rem is forbidden from C (as I0 cap C == {i_mv} or empty)
            forbid_C |= set(i_rem)

            # Enforce compatibility with c_mv in I
            if c_mv is not None:
                forced_from_i = sorted(w for w in i_rem if (adj[c_mv] >> w) & 1)
                for w in forced_from_i:
                    i_rem.remove(w)
                    fixed_S.add(w)
                    w_pref *= weights[w][1]
                    k_rem -= 1
                    used_k += 1
                for x in m0:
                    if (adj[c_mv] >> x) & 1:
                        e_i[x] = 0
                        forbid_I.add(x)

            # Enforce compatibility with i_mv in C
            if i_mv is not None:
                forced_from_c = sorted(v for v in c_rem if not ((adj[i_mv] >> v) & 1))
                for v in forced_from_c:
                    c_rem.remove(v)
                    fixed_S.add(v)
                    w_pref *= weights[v][1]
                    k_rem -= 1
                    used_k += 1
                for x in m0:
                    if not ((adj[i_mv] >> x) & 1):
                        e_c[x] = 0
                        forbid_C.add(x)

            if k_rem < 0 or w_pref == 0:
                continue

            def rec_mod(
                m_set: Set[int],
                ec: Dict[int, int],
                ei: Dict[int, int],
                c_set: Set[int],
                i_set: Set[int],
                kr: int,
                uk: int,
                wp: int,
                fS: Set[int],
                fC: Set[int],
                fI: Set[int],
                noC: Set[int],
                noI: Set[int],
            ):
                if kr < 0 or wp == 0:
                    return
                # Rule M0: any x in m_set with ec[x] == 0 and ei[x] == 0 is forced into S
                m_cur = set(m_set)
                ec_cur = dict(ec)
                ei_cur = dict(ei)
                fS_cur = set(fS)
                changed = True
                while changed:
                    changed = False
                    for x in sorted(m_cur):
                        if ec_cur[x] == 0 and ei_cur[x] == 0:
                            m_cur.remove(x)
                            del ec_cur[x]
                            del ei_cur[x]
                            fS_cur.add(x)
                            wp *= weights[x][1]
                            kr -= 1
                            uk += 1
                            changed = True
                            if kr < 0 or wp == 0:
                                return

                # Check for a modulator vertex with C-conflict degree >= delta or I-conflict degree >= delta
                for x in sorted(m_cur):
                    if ec_cur[x] == 1:
                        conf_c_side = sorted(v for v in c_set if not ((adj[x] >> v) & 1))
                        conf_c_mod = sorted(
                            y for y in m_cur if y != x and ec_cur[y] == 1 and not ((adj[x] >> y) & 1)
                        )
                        if len(conf_c_side) + len(conf_c_mod) >= delta:
                            # Child 1: x in C
                            if kr >= len(conf_c_side):
                                wp1 = wp * weights[x][0]
                                for v in conf_c_side:
                                    wp1 *= weights[v][1]
                                ec1 = dict(ec_cur)
                                ei1 = dict(ei_cur)
                                del ec1[x]
                                del ei1[x]
                                noC1 = set(noC)
                                for y in conf_c_mod:
                                    ec1[y] = 0
                                    noC1.add(y)
                                rec_mod(
                                    m_cur - {x},
                                    ec1,
                                    ei1,
                                    c_set - set(conf_c_side),
                                    i_set,
                                    kr - len(conf_c_side),
                                    uk + len(conf_c_side),
                                    wp1,
                                    fS_cur | set(conf_c_side),
                                    fC | {x},
                                    fI,
                                    noC1,
                                    noI,
                                )
                            # Child 2: x not in C
                            ec2 = dict(ec_cur)
                            ec2[x] = 0
                            rec_mod(
                                m_cur,
                                ec2,
                                ei_cur,
                                c_set,
                                i_set,
                                kr,
                                uk,
                                wp,
                                fS_cur,
                                fC,
                                fI,
                                noC | {x},
                                noI,
                            )
                            return

                    if ei_cur[x] == 1:
                        conf_i_side = sorted(w for w in i_set if (adj[x] >> w) & 1)
                        conf_i_mod = sorted(
                            y for y in m_cur if y != x and ei_cur[y] == 1 and ((adj[x] >> y) & 1)
                        )
                        if len(conf_i_side) + len(conf_i_mod) >= delta:
                            # Child 1: x in I
                            if kr >= len(conf_i_side):
                                wp1 = wp * weights[x][0]
                                for w in conf_i_side:
                                    wp1 *= weights[w][1]
                                ec1 = dict(ec_cur)
                                ei1 = dict(ei_cur)
                                del ec1[x]
                                del ei1[x]
                                noI1 = set(noI)
                                for y in conf_i_mod:
                                    ei1[y] = 0
                                    noI1.add(y)
                                rec_mod(
                                    m_cur - {x},
                                    ec1,
                                    ei1,
                                    c_set,
                                    i_set - set(conf_i_side),
                                    kr - len(conf_i_side),
                                    uk + len(conf_i_side),
                                    wp1,
                                    fS_cur | set(conf_i_side),
                                    fC,
                                    fI | {x},
                                    noC,
                                    noI1,
                                )
                            # Child 2: x not in I
                            ei2 = dict(ei_cur)
                            ei2[x] = 0
                            rec_mod(
                                m_cur,
                                ec_cur,
                                ei2,
                                c_set,
                                i_set,
                                kr,
                                uk,
                                wp,
                                fS_cur,
                                fC,
                                fI,
                                noC,
                                noI | {x},
                            )
                            return

                # Leaf reached! Extract active kernel and free vertices
                m_sorted = sorted(m_cur)
                mc_conf: List[Tuple[int, int]] = []
                mm_c_conf: List[Tuple[int, int]] = []
                mi_conf: List[Tuple[int, int]] = []
                mm_i_conf: List[Tuple[int, int]] = []
                c_act_set: Set[int] = set()
                i_act_set: Set[int] = set()

                for x in m_sorted:
                    if ec_cur[x] == 1:
                        for v in sorted(c_set):
                            if not ((adj[x] >> v) & 1):
                                mc_conf.append((x, v))
                                c_act_set.add(v)
                        for y in m_sorted:
                            if x < y and ec_cur[y] == 1 and not ((adj[x] >> y) & 1):
                                mm_c_conf.append((x, y))
                    if ei_cur[x] == 1:
                        for w in sorted(i_set):
                            if (adj[x] >> w) & 1:
                                mi_conf.append((x, w))
                                i_act_set.add(w)
                        for y in m_sorted:
                            if x < y and ei_cur[y] == 1 and ((adj[x] >> y) & 1):
                                mm_i_conf.append((x, y))

                free_v = sorted((c_set - c_act_set) | (i_set - i_act_set))
                assert len(c_act_set) <= 5 * k_max * max(0, delta - 1)
                assert len(i_act_set) <= 5 * k_max * max(0, delta - 1)
                total_conf = len(mc_conf) + len(mm_c_conf) + len(mi_conf) + len(mm_i_conf)
                assert total_conf <= 10 * k_max * max(0, delta - 1)

                leaves.append(
                    PSumLeafKernel(
                        c_move=c_mv,
                        i_move=i_mv,
                        m_rem=m_sorted,
                        e_c=ec_cur,
                        e_i=ei_cur,
                        c_act=sorted(c_act_set),
                        i_act=sorted(i_act_set),
                        mc_conflicts=mc_conf,
                        mm_c_conflicts=mm_c_conf,
                        mi_conflicts=mi_conf,
                        mm_i_conflicts=mm_i_conf,
                        free_verts=free_v,
                        k_rem=kr,
                        used_k=uk,
                        weight_prefix=wp,
                        fixed_S=fS_cur,
                        fixed_C=set(fC),
                        fixed_I=set(fI),
                        forbid_C=set(noC),
                        forbid_I=set(noI),
                    )
                )

            rec_mod(
                set(m0),
                e_c,
                e_i,
                c_rem,
                i_rem,
                k_rem,
                used_k,
                w_pref,
                fixed_S,
                fixed_C,
                fixed_I,
                forbid_C,
                forbid_I,
            )

    return True, leaves, (m0, c0, i0)

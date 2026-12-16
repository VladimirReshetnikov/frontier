"""Exact Euler-characteristic split star-tree and Maffray-Preissmann C5-core identities,
certifying split recognition, and greedy {2K2, C4, C5} modulator construction."""

from itertools import combinations


def build_adj_masks(n, edges):
    """Build bitmask adjacency list for an n-vertex simple undirected graph."""
    adj = [0] * n
    for u, v in edges:
        if u != v:
            adj[u] |= (1 << v)
            adj[v] |= (1 << u)
    return adj


def is_clique_mask(mask, adj):
    """Return True iff vertex bitmask forms a clique."""
    rem = mask
    while rem:
        lsb = rem & -rem
        v = lsb.bit_length() - 1
        rem ^= lsb
        if (adj[v] & rem) != rem:
            return False
    return True


def is_indep_mask(mask, adj):
    """Return True iff vertex bitmask forms an independent set."""
    rem = mask
    while rem:
        lsb = rem & -rem
        v = lsb.bit_length() - 1
        rem ^= lsb
        if adj[v] & rem:
            return False
    return True


def induced_c5_check(five_verts, adj):
    """Return True iff the 5-tuple of vertices induces C5."""
    sub_mask = 0
    for v in five_verts:
        sub_mask |= (1 << v)
    for v in five_verts:
        deg = (adj[v] & sub_mask).bit_count()
        if deg != 2:
            return False
    # A 5-vertex 2-regular simple graph is connected and isomorphic to C5.
    return True


def enumerate_P_and_Q(verts_mask, adj):
    """Enumerate all split partitions P(H) and transfer triples Q(H) on H = G[verts_mask].

    Returns (P_list, Q_list) where:
      - P_list contains cliques C (as bitmasks, with I = verts_mask ^ C independent),
      - Q_list contains pairs (C_mask, x) with C_mask in P(H), x in C_mask, N_H(x) & I == 0.
    """
    verts = [v for v in range(len(adj)) if (verts_mask >> v) & 1]
    r = len(verts)
    P_list = []
    for sub in range(1 << r):
        c_mask = 0
        for idx in range(r):
            if (sub >> idx) & 1:
                c_mask |= (1 << verts[idx])
        i_mask = verts_mask ^ c_mask
        if is_clique_mask(c_mask, adj) and is_indep_mask(i_mask, adj):
            P_list.append(c_mask)

    Q_list = []
    for c_mask in P_list:
        i_mask = verts_mask ^ c_mask
        rem = c_mask
        while rem:
            lsb = rem & -rem
            x = lsb.bit_length() - 1
            rem ^= lsb
            if (adj[x] & i_mask) == 0:
                Q_list.append((c_mask, x))
    return P_list, Q_list


def check_star_tree_structure(P_list, Q_list):
    """Verify that G(H) = (P(H), Q(H)) is empty (non-split) or a connected star tree (split)."""
    if not P_list:
        return len(Q_list) == 0
    p_set = set(P_list)
    deg = {c: 0 for c in P_list}
    seen_edges = set()
    for c_mask, x in Q_list:
        c2 = c_mask ^ (1 << x)
        if c2 not in p_set:
            return False
        edge = (min(c_mask, c2), max(c_mask, c2))
        if edge in seen_edges:
            return False
        seen_edges.add(edge)
        deg[c_mask] += 1
        deg[c2] += 1
    if len(seen_edges) != len(P_list) - 1:
        return False
    if len(P_list) <= 2:
        return True
    centers = [c for c, d in deg.items() if d == len(P_list) - 1]
    leaves = [c for c, d in deg.items() if d == 1]
    return len(centers) == 1 and len(leaves) == len(P_list) - 1


def enumerate_c5_cores(verts_mask, adj):
    """Return list of induced C5 masks R subseteq verts_mask satisfying the Maffray-Preissmann
    pseudo-split core condition: V_H \\ R = C_R sqcup I_R with C_R clique universal to R and
    I_R independent isolated from R."""
    verts = [v for v in range(len(adj)) if (verts_mask >> v) & 1]
    if len(verts) < 5:
        return []
    valid_cores = []
    for five in combinations(verts, 5):
        if not induced_c5_check(five, adj):
            continue
        r_mask = 0
        for v in five:
            r_mask |= (1 << v)
        rest = verts_mask ^ r_mask
        c_r = 0
        i_r = 0
        ok = True
        rem = rest
        while rem:
            lsb = rem & -rem
            v = lsb.bit_length() - 1
            rem ^= lsb
            nb_r = adj[v] & r_mask
            if nb_r == r_mask:
                c_r |= (1 << v)
            elif nb_r == 0:
                i_r |= (1 << v)
            else:
                ok = False
                break
        if ok and is_clique_mask(c_r, adj) and is_indep_mask(i_r, adj):
            valid_cores.append(r_mask)
    return valid_cores


def is_2k2_c4_free(verts_mask, adj):
    """Directly test whether H = G[verts_mask] is {2K2, C4}-free (pseudo-split)."""
    verts = [v for v in range(len(adj)) if (verts_mask >> v) & 1]
    for four in combinations(verts, 4):
        m4 = 0
        for v in four:
            m4 |= (1 << v)
        degs = [(adj[v] & m4).bit_count() for v in four]
        if degs == [1, 1, 1, 1] or degs == [2, 2, 2, 2]:
            return False
    return True


def is_split_forbidden_free(verts_mask, adj):
    """Directly test whether H = G[verts_mask] is {2K2, C4, C5}-free (split)."""
    if not is_2k2_c4_free(verts_mask, adj):
        return False
    verts = [v for v in range(len(adj)) if (verts_mask >> v) & 1]
    for five in combinations(verts, 5):
        if induced_c5_check(five, adj):
            return False
    return True


def hammer_simeone_split_partition(verts_mask, adj):
    """Hammer-Simeone O(|V|+|E|) split recognition and canonical split partition constructor.

    Returns (True, C0_list, I0_list) if G[verts_mask] is split, else (False, None, None).
    """
    verts = [v for v in range(len(adj)) if (verts_mask >> v) & 1]
    r = len(verts)
    if r == 0:
        return True, [], []
    degs = [(v, (adj[v] & verts_mask).bit_count()) for v in verts]
    degs.sort(key=lambda pair: (-pair[1], pair[0]))
    m = 0
    for idx, (_, d) in enumerate(degs, start=1):
        if d >= idx - 1:
            m = idx
        else:
            break
    lhs = sum(degs[i][1] for i in range(m))
    rhs = m * (m - 1) + sum(degs[i][1] for i in range(m, r))
    if lhs != rhs:
        return False, None, None
    c0 = [degs[i][0] for i in range(m)]
    i0 = [degs[i][0] for i in range(m, r)]
    c_mask = sum(1 << v for v in c0)
    i_mask = sum(1 << v for v in i0)
    assert is_clique_mask(c_mask, adj) and is_indep_mask(i_mask, adj)
    return True, c0, i0


def find_split_obstruction(verts_mask, adj):
    """Deterministically find an induced 2K2, C4, or C5 in G[verts_mask] if non-split.

    Runs in polynomial time: first searches 4-tuples for 2K2 or C4 in O(|V|^4),
    and if {2K2, C4}-free and non-split, finds the unique induced C5 via Theorem 1.1(b)
    degree band in O(|V| + |E|) time!
    """
    is_sp, _, _ = hammer_simeone_split_partition(verts_mask, adj)
    if is_sp:
        return None
    verts = [v for v in range(len(adj)) if (verts_mask >> v) & 1]
    for four in combinations(verts, 4):
        m4 = 0
        for v in four:
            m4 |= (1 << v)
        degs = [(adj[v] & m4).bit_count() for v in four]
        if degs == [1, 1, 1, 1] or degs == [2, 2, 2, 2]:
            return list(four)
    # By Theorem 1.1(b), G[verts_mask] is now a non-split {2K2, C4}-free graph, so its
    # unique induced C5 consists of the 5 vertices of degree |C_R| + 2!
    deg_map = {v: (adj[v] & verts_mask).bit_count() for v in verts}
    freq = {}
    for v, d in deg_map.items():
        freq.setdefault(d, []).append(v)
    for d_star, group in freq.items():
        if len(group) == 5:
            higher = sum(1 for v in verts if deg_map[v] > d_star)
            if d_star == higher + 2 and induced_c5_check(group, adj):
                return sorted(group)
    raise RuntimeError("Unreachable: {2K2, C4}-free non-split graph lacked unique C5 band")


def greedy_split_modulator(n, adj, k):
    """Pack disjoint {2K2, C4, C5} obstructions up to k + 1.

    Returns:
      - (False, obstructions, [], []) if >= k + 1 vertex-disjoint obstructions exist;
      - (True, M0_list, C0_list, I0_list) with |M0_list| <= 5k and G - M0 = C0 sqcup I0 split.
    """
    rem_mask = (1 << n) - 1
    obstructions = []
    while len(obstructions) <= k:
        obs = find_split_obstruction(rem_mask, adj)
        if obs is None:
            break
        obstructions.append(obs)
        for v in obs:
            rem_mask ^= (1 << v)
    if len(obstructions) > k:
        return False, obstructions, [], []
    is_sp, c0, i0 = hammer_simeone_split_partition(rem_mask, adj)
    assert is_sp
    m0 = sorted(v for obs in obstructions for v in obs)
    return True, m0, c0, i0


def bruteforce_split_deletion_poly(n, adj, k, weights=None):
    """Exact ground-truth weighted polynomial sum_{|S| <= k, G-S split} W(S) z^|S|."""
    if weights is None:
        weights = [(1, 1)] * n
    poly = [0] * (k + 1)
    full = (1 << n) - 1
    verts = list(range(n))
    for s_size in range(min(k, n) + 1):
        for s_tuple in combinations(verts, s_size):
            s_mask = 0
            w_prod = 1
            s_set = set(s_tuple)
            for v in range(n):
                if v in s_set:
                    s_mask |= (1 << v)
                    w_prod *= weights[v][1]
                else:
                    w_prod *= weights[v][0]
            if w_prod == 0:
                continue
            is_sp, _, _ = hammer_simeone_split_partition(full ^ s_mask, adj)
            if is_sp:
                poly[s_size] += w_prod
    return poly


def bruteforce_psplit_deletion_poly(n, adj, k, weights=None):
    """Exact ground-truth weighted polynomial sum_{|S| <= k, G-S {2K2,C4}-free} W(S) z^|S|."""
    if weights is None:
        weights = [(1, 1)] * n
    poly = [0] * (k + 1)
    full = (1 << n) - 1
    verts = list(range(n))
    for s_size in range(min(k, n) + 1):
        for s_tuple in combinations(verts, s_size):
            s_mask = 0
            w_prod = 1
            s_set = set(s_tuple)
            for v in range(n):
                if v in s_set:
                    s_mask |= (1 << v)
                    w_prod *= weights[v][1]
                else:
                    w_prod *= weights[v][0]
            if w_prod == 0:
                continue
            if is_2k2_c4_free(full ^ s_mask, adj):
                poly[s_size] += w_prod
    return poly

"""The local models of the paper, evaluated by brute force.

* root-system (pointer) model with an explicit acyclicity test      -> Theorem 3.3
* signed pointer/permutation model (no acyclicity test, one sign)   -> Propositions 5.3, 5.4
* the same signed sum evaluated as the value of a (K, lambda)-clique -> Lemma 6.3

Weights are polynomials stored as dictionaries {(a, k): integer}.  In the edge model the monomial
(a, k) is v^a (x-1)^k; in the vertex model it is z^a t^k.
"""
from itertools import product


# ---------------------------------------------------------------- tiny polynomial arithmetic
def pmul(p, q):
    out = {}
    for (a1, k1), c1 in p.items():
        for (a2, k2), c2 in q.items():
            key = (a1 + a2, k1 + k2)
            out[key] = out.get(key, 0) + c1 * c2
    return out


def padd(p, q, sign=1):
    out = dict(p)
    for key, c in q.items():
        out[key] = out.get(key, 0) + sign * c
    return out


def pclean(p):
    return {k: c for k, c in p.items() if c}


def peval(p, a_val, k_val):
    return sum(c * a_val ** a * k_val ** k for (a, k), c in p.items())


ONE = {(0, 0): 1}


def perm_sign(arcs):
    """Sign of the permutation whose moved points are the keys of `arcs` (src -> tgt)."""
    seen, cycles = set(), 0
    for s in arcs:
        if s in seen:
            continue
        cycles += 1
        x = s
        while x not in seen:
            seen.add(x)
            x = arcs[x]
    return -1 if (len(arcs) - cycles) % 2 else 1


# ---------------------------------------------------------------- the two local systems
class LocalSystem:
    """States on edges, a weight at every vertex, at most one arc per edge.

    edge_states(e)      -> list of states of edge e
    arc(e, s)           -> None or (source, target)
    vweight(v, inc)     -> polynomial; inc is the list of (e, state) over the edges at v.
                           The sum over the private state of v is already taken.
    """

    def __init__(self, n, edges):
        self.n, self.edges = n, [tuple(e) for e in edges]
        self.inc = [[] for _ in range(n)]
        for i, (u, w) in enumerate(self.edges):
            self.inc[u].append(i)
            self.inc[w].append(i)

    def arcs_of(self, assign):
        arcs = {}
        for e, s in assign.items():
            a = self.arc(e, s)
            if a is not None:
                arcs[a[0]] = a[1]
        return arcs

    def value(self):
        """Sum over all edge states of sign(pi) * prod_v vweight (depth-first, pruning zero weights)."""
        m = len(self.edges)
        last = [max(self.inc[v]) if self.inc[v] else -1 for v in range(self.n)]
        ready = [[v for v in range(self.n) if last[v] == i] for i in range(m)]
        base = ONE
        for v in range(self.n):
            if last[v] == -1:
                base = pmul(base, self.vweight(v, []))
        total = {}
        states = [None] * m

        def rec(i, w):
            nonlocal total
            if i == m:
                arcs = self.arcs_of(dict(enumerate(states)))
                total = padd(total, w, perm_sign(arcs))
                return
            for s in self.edge_states(i):
                states[i] = s
                w2 = w
                for v in ready[i]:
                    wv = self.vweight(v, [(e, states[e]) for e in self.inc[v]])
                    if not wv:
                        w2 = None
                        break
                    w2 = pmul(w2, wv)
                if w2 is not None:
                    rec(i + 1, w2)

        if base:
            rec(0, base)
        return pclean(total)


class EdgeModel(LocalSystem):
    """Signed model for Phi_G(v, x) = sum_A v^|A| x^{t(A)}  (Proposition 5.3).
    Edge states: '0' absent, 'I' present and inactive, 'P0'/'P1' pointer of endpoint 0/1,
    'A0'/'A1' permutation arc leaving endpoint 0/1, 'D' root edge.
    `forced` is a set of edge indices that must be present and carry weight 1."""
    S = ["0", "I", "P0", "P1", "A0", "A1", "D"]

    def __init__(self, n, edges, forced=()):
        super().__init__(n, edges)
        self.forced = set(forced)

    def edge_states(self, e):
        return self.S[1:] if e in self.forced else self.S

    def arc(self, e, s):
        u, w = self.edges[e]
        return (u, w) if s == "A0" else (w, u) if s == "A1" else None

    def vweight(self, v, inc):
        coef, a, inactive_ok, active_ok = 1, 0, True, True
        p = ao = ai = d = 0
        dmin = False
        for e, s in inc:
            if s == "0":
                continue
            side = 0 if self.edges[e][0] == v else 1
            if side == 0 and e not in self.forced:
                a += 1                                   # edge weight v, charged to endpoint 0
            if s == "I":
                active_ok = False
                continue
            inactive_ok = False
            if s == "P%d" % side:
                p += 1
            elif s == "A%d" % side:
                ao += 1
            elif s == "A%d" % (1 - side):
                ai += 1
            elif s == "D":
                d += 1
                dmin = side == 0
        out = {}
        if inactive_ok:
            out = padd(out, {(a, 0): 1})
        if active_ok:
            key = (p, ao, ai, d)
            if key == (0, 0, 0, 0):
                out = padd(out, {(a, 1): 1})             # root vertex, weight (x-1)
            elif key == (0, 0, 0, 1):
                out = padd(out, {(a, 1): -1} if dmin else {(a, 0): 1})   # root edge, weight -(x-1)
            elif key == (1, 0, 0, 0):
                out = padd(out, {(a, 0): 1})             # pointer vertex
            elif key == (0, 1, 1, 0):
                out = padd(out, {(a, 0): -1})            # moved vertex, weight -1
        return pclean(out)


class VertexModel(LocalSystem):
    """Signed model for Psi_G(z, t) = sum_{S: G[S] pseudoforest} z^|S| t^{tau(G[S])}  (Proposition 5.4).
    Edge states: 'n00','n01','n10' (edge not in G[S]; digits = membership of endpoints 0,1),
    'C' root-cycle edge, 'D' root edge, 'P0','P1','A0','A1' as in the edge model.
    `forced` edges join two copies of one vertex: both copies are in S or neither, and only
    vertices listed in `counted` contribute a factor z."""
    S = ["n00", "n01", "n10", "C", "D", "P0", "P1", "A0", "A1"]

    def __init__(self, n, edges, forced=(), counted=None):
        super().__init__(n, edges)
        self.forced = set(forced)
        self.counted = set(range(n)) if counted is None else set(counted)

    def edge_states(self, e):
        return [s for s in self.S if s not in ("n01", "n10")] if e in self.forced else self.S

    def arc(self, e, s):
        u, w = self.edges[e]
        return (u, w) if s == "A0" else (w, u) if s == "A1" else None

    def vweight(self, v, inc):
        out = {}
        zexp = 1 if v in self.counted else 0
        # v not in S: every incident edge must say so
        if all(s[0] == "n" and s[1 + (0 if self.edges[e][0] == v else 1)] == "0" for e, s in inc):
            out = padd(out, ONE)
        # v in S
        ok = True
        c = p = ao = ai = d = 0
        dmin = False
        for e, s in inc:
            side = 0 if self.edges[e][0] == v else 1
            if s[0] == "n":
                if s[1 + side] != "1":
                    ok = False
                    break
                continue
            if s == "C":
                c += 1
            elif s == "D":
                d += 1
                dmin = side == 0
            elif s == "P%d" % side:
                p += 1
            elif s == "A%d" % side:
                ao += 1
            elif s == "A%d" % (1 - side):
                ai += 1
        if ok:
            key = (c, p, ao, ai, d)
            if key == (0, 0, 0, 0, 0):
                out = padd(out, {(zexp, 1): 1})          # root vertex, weight t
            elif key == (0, 0, 0, 0, 1):
                out = padd(out, {(zexp, 1): -1} if dmin else {(zexp, 0): 1})   # root edge, weight -t
            elif key == (2, 0, 0, 0, 0):
                out = padd(out, {(zexp, 0): 1})          # vertex on a root cycle
            elif key == (0, 1, 0, 0, 0):
                out = padd(out, {(zexp, 0): 1})          # pointer vertex
            elif key == (0, 0, 1, 1, 0):
                out = padd(out, {(zexp, 0): -1})         # moved vertex
        return pclean(out)


# ---------------------------------------------------------------- Theorem 3.3 with explicit acyclicity
def root_system_sum(n, edges):
    """sum over root systems (C, U, D) and acyclic pointer structures of t^|U| (-t)^|D|, as {k: coeff of t^k}."""
    m = len(edges)
    inc = [[] for _ in range(n)]
    for i, (u, w) in enumerate(edges):
        inc[u].append(i)
        inc[w].append(i)
    total = {}
    # edge roles: C, D, P0, P1 ; vertex role root U is implied by having no C/D/own pointer
    for roles in product(("C", "D", "P0", "P1"), repeat=m):
        ptr, ok, nU, nD = {}, True, 0, 0
        for v in range(n):
            c = sum(1 for e in inc[v] if roles[e] == "C")
            d = sum(1 for e in inc[v] if roles[e] == "D")
            own = [e for e in inc[v] if roles[e] == "P%d" % (0 if edges[e][0] == v else 1)]
            key = (c, d, len(own))
            if key == (0, 0, 0):
                nU += 1
            elif key == (2, 0, 0) or key == (0, 1, 0):
                pass
            elif key == (0, 0, 1):
                e = own[0]
                ptr[v] = edges[e][1] if edges[e][0] == v else edges[e][0]
            else:
                ok = False
                break
        if not ok:
            continue
        nD = sum(1 for r in roles if r == "D")
        # acyclicity of the pointer structure
        acyclic = True
        for s in ptr:
            x, steps = s, 0
            while x in ptr and steps <= n:
                x = ptr[x]
                steps += 1
            if steps > n:
                acyclic = False
                break
        if acyclic:
            k = nU + nD
            total[k] = total.get(k, 0) + (-1) ** nD
    return {k: c for k, c in total.items() if c}


# ---------------------------------------------------------------- sign factorisation (Lemma 6.2)
def inversions(arcs, key):
    """Number of pairs of arcs (u->v), (u'->v') with key(u) < key(u') and key(v) > key(v')."""
    items = sorted(arcs.items(), key=lambda a: key(a[0]))
    return sum(1 for i in range(len(items)) for j in range(i + 1, len(items))
               if key(items[i][1]) > key(items[j][1]))


def sign_pieces(arcs, group, K):
    """Return (X1, [loc_g for g in range(K)]) of Lemma 6.2 for the order (group, vertex)."""
    N = [[0] * K for _ in range(K)]
    for s, t in arcs.items():
        N[group[s]][group[t]] += 1
    X1 = sum(N[a][b] * N[a2][b2] for a in range(K) for a2 in range(a + 1, K)
             for b in range(K) for b2 in range(b))
    key = lambda v: (group[v], v)
    items = list(arcs.items())
    loc = [0] * K
    for i in range(len(items)):
        for j in range(i + 1, len(items)):
            (u, v), (u2, v2) = items[i], items[j]
            inv = (key(u) < key(u2)) != (key(v) < key(v2))
            if not inv:
                continue
            if group[u] == group[u2]:
                loc[group[u]] += 1
            elif group[v] == group[v2]:
                loc[group[v]] += 1
    return X1, loc, N


# ---------------------------------------------------------------- the clique form (Lemma 6.3)
def clique_value(system, group, K, point):
    """Evaluate the signed sum of `system` at the numeric point `point` as the value of a K-clique:
    sum over the states of crossing edges and over the parity register of prod_g W_g.
    Each W_g sees only the edges at group g and its own row of the register."""
    edges, n = system.edges, system.n
    m = len(edges)
    crossing = [e for e in range(m) if group[edges[e][0]] != group[edges[e][1]]]
    internal = [[e for e in range(m) if group[edges[e][0]] == g == group[edges[e][1]]] for g in range(K)]
    key = lambda v: (group[v], v)

    def table(g, cross_assign):
        """dict: row parity vector of N (arcs leaving g, by target group) -> signed partial sum."""
        out = {}
        mine = {e: s for e, s in cross_assign.items() if g in (group[edges[e][0]], group[edges[e][1]])}
        for states in product(*[system.edge_states(e) for e in internal[g]]):
            assign = dict(mine)
            assign.update(zip(internal[g], states))
            w = 1
            for v in range(n):
                if group[v] != g:
                    continue
                wv = system.vweight(v, [(e, assign[e]) for e in system.inc[v]])
                if not wv:
                    w = 0
                    break
                w *= peval(wv, *point)
            if w == 0:
                continue
            arcs = system.arcs_of(assign)                 # every arc with an endpoint in g
            items = list(arcs.items())
            loc = 0
            for i in range(len(items)):
                for j in range(i + 1, len(items)):
                    (u, v), (u2, v2) = items[i], items[j]
                    if (key(u) < key(u2)) == (key(v) < key(v2)):
                        continue
                    if group[u] == group[u2] == g:
                        loc += 1
                    elif group[u] != group[u2] and group[v] == group[v2] == g:
                        loc += 1
            row = [0] * K
            for s, t in items:
                if group[s] == g:
                    row[group[t]] ^= 1
            row = tuple(row)
            out[row] = out.get(row, 0) + (-1) ** loc * w
        return out

    total = 0
    for states in product(*[system.edge_states(e) for e in crossing]):
        cross_assign = dict(zip(crossing, states))
        tabs = [table(g, cross_assign) for g in range(K)]
        if any(not t for t in tabs):
            continue
        for rows in product(*[list(t.items()) for t in tabs]):
            P = [r[0] for r in rows]
            X1 = sum(P[a][b] * P[a2][b2] for a in range(K) for a2 in range(a + 1, K)
                     for b in range(K) for b2 in range(b))
            val = (-1) ** X1
            for r in rows:
                val *= r[1]
            total += val
    return total

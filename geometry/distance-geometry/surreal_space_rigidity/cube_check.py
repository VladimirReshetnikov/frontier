#!/usr/bin/env python3
"""
Exhaustive check of the combinatorial part of the proof of Proposition 5.1.

A vertex v of the cube has neighbours z_1..z_N; every pair spans a face v, z_i, w_ij, z_j whose
image is a simple closed chain, hence of family (R), (C), (C') or (M) of Theorem B.  We
enumerate all assignments of types to v and the z_i (parameters up to renaming), all choices
of a family for every face, the forced equalities of directions, and test the condition
(11): neither z_i, z_j nor w_ij, w_il may agree in kind, parameter and direction.

Result expected:  with N = 4 every consistent assignment gives the edge v z_1 the class S or D_=;
with N = 3 there are consistent assignments with class D_ne (Remark 5.3).
"""
import itertools, sys
PROPER = 'EAB'
ONE = -1                                    # parameter of the kind O

def third(k1, k2):
    return [k for k in PROPER if k not in (k1, k2)][0]

def face_options(tv, ti, tj):
    """all ways the face v, z_i, w, z_j can belong to a family.  Returns a list of
    (name, w_type or None (fresh), dir_equalities) where dir_equalities is a list of pairs
    among 'v','i','j','w'."""
    out = []
    (kv, pv), (ki, pi), (kj, pj) = tv, ti, tj
    # (R)
    if tv == ti == tj:
        out.append(('R', None, []))            # w has the type of v but an unrelated direction
    # (C): v=(X,q), neighbours (X,q) and (Y,q), opposite (Y,q)
    if kv in PROPER:
        for a, b in ((ti, tj), (tj, ti)):
            if a == tv and b[0] in PROPER and b[0] != kv and b[1] == pv:
                out.append(('C', None, []))
    # (C'): v=(X,p), neighbours (X,p') and (Y,p'), opposite (Y,p)
    if kv in PROPER:
        for a, b in ((ti, tj), (tj, ti)):
            if a[0] == kv and a[1] != pv and a[1] != ONE and b[0] in PROPER and b[0] != kv and b[1] == a[1]:
                out.append(("C'", None, []))
    # (M), v fixed: neighbours (Y,p),(Z,p), Y != Z proper, kind of v not in {Y,Z}
    if ki in PROPER and kj in PROPER and ki != kj and pi == pj and kv not in (ki, kj):
        out.append(('Mm', None, [('i', 'j')]))
    # (M), v mirror: v proper, partner w=(W,q_v) same direction, neighbours of kind third(X0,W) or O
    if kv in PROPER:
        for W in PROPER:
            if W == kv: continue
            X = third(kv, W)
            if ki in (X, 'O') and kj in (X, 'O'):
                out.append(('Mf', (W, pv), [('v', 'w')]))
    return out

def edge_class(tv, tz):
    if tv == tz: return 'S'
    if tv[0] == tz[0]: return 'K'
    return 'D=' if tv[1] == tz[1] else 'Dne'

def types_for(N, tv):
    """types of z_1..z_N with parameters canonically named 0,1,2,..."""
    used0 = [tv[1]] if tv[1] != ONE else []
    def rec(k, used):
        if k == N:
            yield (); return
        for kind in 'OEAB':
            if kind == 'O':
                for rest in rec(k + 1, used): yield ((kind, ONE),) + rest
            else:
                for p in used + [len(used)]:
                    nu = used if p in used else used + [p]
                    for rest in rec(k + 1, nu): yield ((kind, p),) + rest
    yield from rec(0, used0)

def consistent(N, tv, tz):
    """yield consistent family choices"""
    pairs = list(itertools.combinations(range(N), 2))
    opts = []
    for (i, j) in pairs:
        o = face_options(tv, tz[i], tz[j])
        if not o: return
        opts.append(o)
    for choice in itertools.product(*opts):
        # union-find on directions of v, z_i, w_ij
        nodes = ['v'] + ['z%d' % i for i in range(N)] + ['w%d%d' % p for p in pairs]
        parent = {n: n for n in nodes}
        def find(a):
            while parent[a] != a: a = parent[a]
            return a
        wtype = {}
        for (i, j), (name, wt, eqs) in zip(pairs, choice):
            loc = {'v': 'v', 'i': 'z%d' % i, 'j': 'z%d' % j, 'w': 'w%d%d' % (i, j)}
            wtype[(i, j)] = wt
            for a, b in eqs: parent[find(loc[a])] = find(loc[b])
        ok = True
        for (i, j) in pairs:                       # condition (11) for z_i, z_j
            if tz[i] == tz[j] and find('z%d' % i) == find('z%d' % j): ok = False
        for p1, p2 in itertools.combinations(pairs, 2):      # condition (11) for w_ij, w_il
            if len(set(p1) & set(p2)) == 1 and wtype[p1] is not None and wtype[p1] == wtype[p2] \
               and find('w%d%d' % p1) == find('w%d%d' % p2): ok = False
        if ok: yield choice

for N in (3, 4):
    classes = {}
    for tv in (('O', ONE), ('E', 0)):
        for tz in types_for(N, tv):
            for choice in consistent(N, tv, tz):
                c = edge_class(tv, tz[0])
                classes.setdefault(c, (tv, tz, [n for n, _, _ in choice]))
    print("N = %d: classes of the edge v z_1 in consistent assignments:" % N, sorted(classes))
    for c in sorted(classes): print("      example for", c, ":", classes[c])
    if N == 4: assert set(classes) <= {'S', 'D='}
    if N == 3: assert 'Dne' in classes
print("cube check passed")

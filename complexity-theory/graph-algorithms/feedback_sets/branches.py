"""Disjoint branches for binary triggers and sparse links. Standard library only."""
from collections import defaultdict, Counter
from itertools import combinations


def label_branches(vertices, triggers, r, d, stats=None):
    """triggers is a sequence (x,y,label). r bounds distinct fired labels.
    Yields (pins, forbidden kept pairs, container). True means kept.
    Only assignments firing <= r labels are guaranteed coverage.
    """
    vertices = tuple(sorted(vertices))
    triggers = sorted(set((min(x, y), max(x, y), a) for x, y, a in triggers))
    stats = Counter() if stats is None else stats
    cap = r // d
    def visit(pin, owners, paid, nstar, nunit):
        if len(paid) > r or nunit > cap:
            return
        if nstar*d*d > r + 2*d*len(vertices):
            return
        # One owner per previously allocated label. Keep previous assignments
        # even when the owner was subsequently pinned.
        owned = defaultdict(set)
        for a, v in owners.items():
            owned[v].add(a)
        for v in vertices:
            if v not in pin and len(owned[v]) >= d:
                stats['owner'] += 1
                yield from visit({**pin, v: False}, owners, paid, nstar, nunit)
                yield from visit({**pin, v: True}, owners, paid | owned[v], nstar, nunit+1)
                return
        # Use a formal copy on each side. Even a test with x=y is allowed.
        # Assigning an item to a pinned owner is safe. Account for it immediately.
        residual = defaultdict(list)
        for x,y,a in triggers:
            if pin.get(x, True) and pin.get(y, True) and a not in owners:
                residual[x].append((y,a))
                if y != x:
                    residual[y].append((x,a))
        covered = set(owners)
        full = {}
        for x in vertices:
            trial, load = {}, Counter()
            for y,a in residual[x]:
                if a in trial or load[y] >= d:
                    continue
                trial[a] = y
                load[y] += 1
                if len(trial) == d*d:
                    break
            if len(trial) == d*d:
                stats['star'] += 1
                if x not in pin:
                    yield from visit({**pin, x: False}, owners, paid, nstar, nunit)
                # An owner already pinned kept can receive more allocations.
                new = {a for a,y in trial.items() if y == x or pin.get(y, False)}
                yield from visit({**pin, x: True}, {**owners, **trial},
                                 paid | new | owned[x], nstar+1, nunit)
                return
            covered.update(trial)
            full[x] = {y for y in load if load[y] == d}
        bypair = defaultdict(set)
        for x,y,a in triggers:
            if pin.get(x, True) and pin.get(y, True) and a not in covered:
                assert y in full[x]
                bypair[x,y].add(a)
        pairs = sorted(bypair)
        def finish(i, pins, forbidden, box, forced, accepted):
            if len(forced) > r or accepted > cap:
                return
            while i < len(pairs):
                x,y = pairs[i]
                i += 1
                if not pins.get(x, True) or not pins.get(y, True):
                    continue
                extra = bypair[x,y] - box
                if len(extra) < d:
                    box = box | extra
                    continue
                stats['pair'] += 1
                if not (pins.get(x, False) and pins.get(y, False)):
                    yield from finish(i, pins, forbidden+[(x,y)], box, forced, accepted)
                yield from finish(i, {**pins, x: True, y: True}, forbidden,
                                  box | extra, forced | extra, accepted+1)
                return
            yield pins, forbidden, box
        yield from finish(0, pin, [], covered, paid, 0)
    yield from visit({}, {}, set(), 0, 0)


def link_branches(links, nr, k, c, d, stats=None):
    """links is simple bipartite. R labels are distinct from left copies.
    Solutions miss <=k rights. Every kept right subset Q receives <= |Q|+c
    links from kept lefts. Returns left pins, right pins, surviving links.
    """
    stats = Counter() if stats is None else stats
    links = sorted(set(links))
    def visit(lp, rp, nleft, nright):
        if nleft*d**3 > nr+c+k*d or nright*(d-1) > c:
            return
        if sum(not v for v in rp.values()) > k:
            return
        supported = Counter(y for x,y in links if lp.get(x, False) and rp.get(y, True))
        for y in sorted(supported):
            if y not in rp and supported[y] >= d:
                stats['right'] += 1
                yield from visit(lp, {**rp, y: False}, nleft, nright)
                yield from visit(lp, {**rp, y: True}, nleft, nright+1)
                return
        deg = Counter(x for x,y in links if x not in lp and rp.get(y, True))
        for x in sorted(deg):
            if deg[x] >= d**3:
                stats['left'] += 1
                yield from visit({**lp, x: False}, rp, nleft, nright)
                yield from visit({**lp, x: True}, rp, nleft+1, nright)
                return
        if sum(supported.values()) <= nr+c+k*d:
            yield lp, rp, {(x,y) for x,y in links if lp.get(x, True) and rp.get(y, True)}
    yield from visit({}, {}, 0, 0)


def forest_structure(n, edges, X):
    T = set(range(n)) - set(X)
    adj = {u: set() for u in T}
    stubs = []
    for u,v in edges:
        if u in T and v in T:
            adj[u].add(v)
            adj[v].add(u)
        elif (u in T) != (v in T):
            stubs.append((u,v) if v in T else (v,u))
    path = {}
    for root in sorted(T):
        if root in path:
            continue
        path[root] = [root]
        queue = [root]
        for u in queue:
            for v in sorted(adj[u]):
                if v not in path:
                    path[v] = path[u]+[v]
                    queue.append(v)
                elif len(path[u]) < 2 or v != path[u][-2]:
                    raise ValueError('G-X must be a forest')
    triggers = set()
    for (x,u),(y,v) in combinations(stubs, 2):
        if path[u][0] == path[v][0]:
            a = next(w for w in reversed(path[u]) if w in path[v])
            triggers.add((min(x,y),max(x,y),a))
    return adj, stubs, triggers


def pieces(adj, stubs, hubs):
    remaining = set(adj)-hubs
    out = []
    while remaining:
        root = min(remaining)
        remaining.remove(root)
        comp, ports = [root], []
        for u in comp:
            for v in sorted(adj[u]):
                if v in hubs:
                    ports.append((v,u))
                elif v in remaining:
                    remaining.remove(v)
                    comp.append(v)
        out.append((set(comp), ports, [(x,u) for x,u in stubs if u in comp]))
    return out


def branches(n, edges, X, k, d=2, stats=None):
    """Small reference iterator. X is supplied, not approximated."""
    X = set(X)
    adj, stubs, tr = forest_structure(n, edges, X)
    for pin, forbid, H in label_branches(X, tr, len(X)+2*k, d, stats):
        parts = pieces(adj, stubs, H)
        links = {(x,('v',y)) for x,y in edges if x in X and y in X}
        links.update((x,('v',u)) for x,u in stubs if u in H)
        for j,(_,bs,att) in enumerate(parts):
            if bs:
                right = ('v',bs[0][0]) if len(bs)==1 else ('c',j)
                links.update((x,right) for x,_ in att)
        for lp,rp,live in link_branches(links, len({y for _,y in links}),
                                        k, 2*len(X)+k, d, stats):
            merged = dict(pin)
            bad = False
            for i,b in list(lp.items()) + [(a,b) for (t,a),b in rp.items() if t=='v']:
                if i in merged and b != merged[i]:
                    bad = True
                merged[i] = b
            if bad or any(not b and t=='c' for (t,a),b in rp.items()):
                continue
            if any(merged.get(x, False) and merged.get(y, False) for x,y in forbid):
                continue
            yield merged, forbid, H, parts, live


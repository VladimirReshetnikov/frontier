#!/usr/bin/env python3
"""
msl_grating_analysis.py

Reproduces the Mitchell-Steadman-Liggett (1976) 3-operation integer-array
(grating) generator for rectangular dissections, compares raw vs.
incompressible gratings against true topological equivalence (A181594 / D4),
and catalogs all 11 topological classes at n = 7 that admit two distinct
incompressible gratings (explaining the 685 vs. 674 discrepancy).
"""

def canon_grid(grid):
    """Canonical D4-invariant representation of a 2D integer-array grating."""
    def relabel(g):
        mp = {}
        nxt = 1
        out = []
        for row in g:
            nrow = []
            for x in row:
                if x not in mp:
                    mp[x] = nxt
                    nxt += 1
                nrow.append(mp[x])
            out.append(tuple(nrow))
        return tuple(out)

    def rot90(g):
        r, c = len(g), len(g[0])
        return [[g[r - 1 - j][i] for j in range(r)] for i in range(c)]

    def flipH(g):
        return [row[::-1] for row in g]

    syms = []
    cur = [list(row) for row in grid]
    for _ in range(4):
        syms.append(relabel(cur))
        syms.append(relabel(flipH(cur)))
        cur = rot90(cur)
    return min(syms)


def grid_to_d4_topo_sig(grid):
    """Canonical D4-invariant topological (1-skeleton) signature of a grating."""
    R, C = len(grid), len(grid[0])
    bb = {}
    for r in range(R):
        for c in range(C):
            v = grid[r][c]
            if v not in bb:
                bb[v] = [c, r, c + 1, r + 1]
            else:
                b = bb[v]
                if c < b[0]: b[0] = c
                if r < b[1]: b[1] = r
                if c + 1 > b[2]: b[2] = c + 1
                if r + 1 > b[3]: b[3] = r + 1
    rects = list(bb.values())
    h_segs, v_segs, verts = {}, {}, set()
    for x1, y1, x2, y2 in rects:
        h_segs.setdefault(y1, []).append((x1, x2))
        h_segs.setdefault(y2, []).append((x1, x2))
        v_segs.setdefault(x1, []).append((y1, y2))
        v_segs.setdefault(x2, []).append((y1, y2))
        verts.update([(x1, y1), (x1, y2), (x2, y1), (x2, y2)])
    adj = {v: [None, None, None, None] for v in verts}
    vby, vbx = {}, {}
    for x, y in verts:
        vby.setdefault(y, []).append(x)
        vbx.setdefault(x, []).append(y)
    for y, xs in vby.items():
        xs.sort()
        for i in range(len(xs) - 1):
            if any(s1 <= xs[i] and xs[i + 1] <= s2 for s1, s2 in h_segs[y]):
                adj[(xs[i], y)][0] = (xs[i + 1], y)
                adj[(xs[i + 1], y)][2] = (xs[i], y)
    for x, ys in vbx.items():
        ys.sort()
        for i in range(len(ys) - 1):
            if any(s1 <= ys[i] and ys[i + 1] <= s2 for s1, s2 in v_segs[x]):
                adj[(x, ys[i])][1] = (x, ys[i + 1])
                adj[(x, ys[i + 1])][3] = (x, ys[i])
    W, H = C, R

    def bfs(st, dm):
        vid = {st: 0}
        order = [st]
        sig = []
        idx = 0
        while idx < len(order):
            u = order[idx]
            idx += 1
            row = []
            for d in dm:
                v = adj[u][d]
                if v is None:
                    row.append(-1)
                else:
                    if v not in vid:
                        vid[v] = len(order)
                        order.append(v)
                    row.append(vid[v])
            sig.append(tuple(row))
        return tuple(sig)

    syms = [
        ((0, 0), (0, 1, 2, 3)), ((W, 0), (1, 2, 3, 0)),
        ((W, H), (2, 3, 0, 1)), ((0, H), (3, 0, 1, 2)),
        ((W, 0), (2, 1, 0, 3)), ((0, H), (0, 3, 2, 1)),
        ((0, 0), (1, 0, 3, 2)), ((W, H), (3, 2, 1, 0)),
    ]
    return min(bfs(st, dm) for st, dm in syms)


def get_bboxes(grid):
    R, C = len(grid), len(grid[0])
    bb = {}
    for r in range(R):
        for c in range(C):
            v = grid[r][c]
            if v not in bb:
                bb[v] = [r, c, r, c]
            else:
                b = bb[v]
                if r < b[0]: b[0] = r
                if c < b[1]: b[1] = c
                if r > b[2]: b[2] = r
                if c > b[3]: b[3] = c
    return bb


def can_delete_col(grid, c):
    """True iff column c can be removed without losing a room or changing topology."""
    R, C = len(grid), len(grid[0])
    if C <= 1 or c == 0 or c == C - 1:
        return False
    bb = get_bboxes(grid)
    for _, (r1, c1, r2, c2) in bb.items():
        if c1 == c and c2 == c:
            return False
    for r in range(R - 1):
        a, b = grid[r][c], grid[r + 1][c]
        if a != b:
            if grid[r][c + 1] != a and grid[r + 1][c - 1] != b:
                return False
            if grid[r][c - 1] != a and grid[r + 1][c + 1] != b:
                return False
    return True


def is_incompressible(grid):
    R, C = len(grid), len(grid[0])
    for c in range(C):
        if can_delete_col(grid, c):
            return False
    tgrid = [[grid[r][c] for r in range(R)] for c in range(C)]
    for r in range(R):
        if can_delete_col(tgrid, r):
            return False
    return True


def msl_step(grid):
    """Apply the three Mitchell-Steadman-Liggett (1976) operations to a grating."""
    bb = get_bboxes(grid)
    n_new = max(bb.keys()) + 1
    res = []

    # Operation 2: subdivide any multi-cell rectangle along an existing grid line
    for _, (r1, c1, r2, c2) in bb.items():
        for c_split in range(c1, c2):
            ng = [list(row) for row in grid]
            for r in range(r1, r2 + 1):
                for c in range(c_split + 1, c2 + 1):
                    ng[r][c] = n_new
            res.append(ng)
        for r_split in range(r1, r2):
            ng = [list(row) for row in grid]
            for r in range(r_split + 1, r2 + 1):
                for c in range(c1, c2 + 1):
                    ng[r][c] = n_new
            res.append(ng)

    # Operations 1 (full strip) & 3 (extend k=1..r-1 edge rectangles) on all 4 sides
    def rot90(g):
        r, c = len(g), len(g[0])
        return [[g[r - 1 - j][i] for j in range(r)] for i in range(c)]

    cur = [list(row) for row in grid]
    for _ in range(4):
        top = cur[0]
        runs = []
        i = 0
        while i < len(top):
            j = i
            while j < len(top) and top[j] == top[i]:
                j += 1
            runs.append((i, j, top[i]))
            i = j
        res.append([[n_new] * len(top)] + [list(row) for row in cur])
        for k in range(1, len(runs)):
            sc = runs[k][0]
            res.append([list(top[:sc]) + [n_new] * (len(top) - sc)] + [list(row) for row in cur])
            sc2 = runs[len(runs) - k][0]
            res.append([[n_new] * sc2 + list(top[sc2:])] + [list(row) for row in cur])
        cur = rot90(cur)
    return res


def main():
    print("n | Raw MSL gratings | Incompressible MSL | Topological classes (within MSL)")
    gen_raw = {canon_grid([[1]]): [[1]]}
    gen_inc = {canon_grid([[1]]): [[1]]}
    print("1 | 1 | 1 | 1")

    n7_dups = None
    for n in range(2, 9):
        nxt_raw = {}
        for g in gen_raw.values():
            for ng in msl_step(g):
                c = canon_grid(ng)
                if c not in nxt_raw:
                    nxt_raw[c] = ng
        gen_raw = nxt_raw

        nxt_inc = {}
        for g in gen_inc.values():
            for ng in msl_step(g):
                if is_incompressible(ng):
                    c = canon_grid(ng)
                    if c not in nxt_inc:
                        nxt_inc[c] = ng
        gen_inc = nxt_inc

        by_topo = {}
        for c, g in gen_inc.items():
            s = grid_to_d4_topo_sig(g)
            by_topo.setdefault(s, []).append(c)
        print(f"{n} | {len(gen_raw)} | {len(gen_inc)} | {len(by_topo)}")
        if n == 7:
            n7_dups = [sorted(gs) for gs in by_topo.values() if len(gs) > 1]
            n7_dups.sort()

    print(f"\nAll {len(n7_dups)} topological classes at n = 7 with 2 incompressible gratings:")
    for idx, gs in enumerate(n7_dups, 1):
        dims = [f"{len(g)}x{len(g[0])}" for g in gs]
        print(f"\nPair {idx} (dimensions {', '.join(dims)}):")
        max_r = max(len(g) for g in gs)
        for r in range(max_r):
            parts = []
            for g in gs:
                if r < len(g):
                    parts.append("".join(str(x) for x in g[r]).ljust(6))
                else:
                    parts.append(" " * 6)
            print("  " + "   |   ".join(parts))


if __name__ == "__main__":
    main()

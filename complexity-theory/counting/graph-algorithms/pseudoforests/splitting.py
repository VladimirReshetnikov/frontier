"""Lemma 7.1: replace every vertex of degree > 3 by a path of copies joined by forced edges."""


def split_high_degree(n, edges):
    """Return (n2, edges2, forced, rep): forced = indices of path edges, rep[v] = first copy of v."""
    deg = [0] * n
    for u, w in edges:
        deg[u] += 1
        deg[w] += 1
    copies, nxt, edges2, forced = {}, 0, [], []
    for v in range(n):
        r = deg[v] if deg[v] > 3 else 1
        copies[v] = list(range(nxt, nxt + r))
        nxt += r
        for i in range(r - 1):
            forced.append(len(edges2))
            edges2.append((copies[v][i], copies[v][i + 1]))
    used = [0] * n

    def port(v):
        if len(copies[v]) == 1:
            return copies[v][0]
        used[v] += 1
        return copies[v][used[v] - 1]

    for u, w in edges:
        a, b = port(u), port(w)
        edges2.append((min(a, b), max(a, b)))
    return nxt, edges2, forced, [copies[v][0] for v in range(n)]

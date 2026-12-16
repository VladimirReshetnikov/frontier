#!/usr/bin/env python3
"""Exploration: mixed area measure S(P,B) for B = conv(P u {c_i : i in I}).

S(P,B) is carried by the six edge arcs and the four facet normals of P.
For every configuration we compute the arc sums and facet atoms from the
z-minimisers on the vertex set of B, and then every partition into four
groups.  T = |det| in units where T(P,P)=1, so that rho^3 >= 27 T.
Numerical exploration only.
"""
import itertools
import numpy as np

PAIRS = [(i, j) for i in range(4) for j in range(i + 1, 4)]


def set_partitions(n, k):
    """All partitions of range(n) into exactly k nonempty blocks, as label tuples."""
    out = []

    def rec(i, labels, used):
        if i == n:
            if used == k:
                out.append(tuple(labels))
            return
        for g in range(min(used + 1, k)):
            if (n - i - 1) < (k - max(used, g + 1)):
                continue
            rec(i + 1, labels + [g], max(used, g + 1))

    rec(0, [], 0)
    return out


PARTS = {n: np.array(set_partitions(n, 4)) for n in (4, 5, 6, 7, 8, 9, 10)}


def measure(a, N, I):
    """Return list of vectors (in u-coefficients, length 4) of S(P,B_I).

    N[i,j] = z_j(c_i) (diagonal N[i,i] = -a_i).  Vertices of B: v_m (z=e_m) and c_i, i in I.
    """
    verts = [np.eye(4)[m] for m in range(4)] + [N[i] for i in I]
    verts = np.array(verts)
    vecs = []
    mu = verts.min(axis=0)
    # facet atoms: only if the face is the facet of P (mu_s == 0 and no contact has z_s<=0)
    for s in range(4):
        if mu[s] >= 0:
            w = np.zeros(4)
            w[s] = 1.0
            vecs.append(w)
    for (s, t) in PAIRS:
        # q_s^{(t)}: among minimisers of z_s, lowest z_t
        cand = verts[np.abs(verts[:, s] - mu[s]) < 1e-12]
        zt = cand[:, t].min()
        cand2 = verts[np.abs(verts[:, t] - mu[t]) < 1e-12]
        zs = cand2[:, s].min()
        w = np.zeros(4)
        w[s] = zt - mu[t]
        w[t] = zs - mu[s]
        if w[s] > 1e-13 or w[t] > 1e-13:
            vecs.append(w)
    return np.array(vecs)


def best_T(vecs, return_all=False):
    n = len(vecs)
    if n < 4:
        return 0.0, None
    parts = PARTS[n]
    # group sums: G[p,g,:] = sum_{v: parts[p,v]==g} vecs[v]
    onehot = (parts[:, :, None] == np.arange(4)[None, None, :]).astype(float)  # p,v,g
    G = np.einsum('pvg,vc->pgc', onehot, vecs)
    # determinant of three groups in basis u1,u2,u3 with u0 = -(u1+u2+u3)
    M = G[:, :3, 1:] - G[:, :3, 0:1]
    d = np.abs(np.linalg.det(M))
    if return_all:
        return d, parts
    k = int(np.argmax(d))
    return float(d[k]), parts[k]


SUBSETS = [I for k in (2, 3, 4) for I in itertools.combinations(range(4), k)]


def all_T(a, Y, subsets=SUBSETS):
    N = Y - a[None, :]
    N = N.copy()
    for i in range(4):
        N[i, i] = -a[i]
    out = {}
    for I in subsets:
        vecs = measure(a, N, I)
        out[I] = best_T(vecs)
    return out


if __name__ == '__main__':
    import sys
    from relax import unpack
    x = np.load(sys.argv[1])
    a, Y, b, th = unpack(x)
    np.set_printoptions(precision=4, suppress=True, linewidth=150)
    res = all_T(a, Y)
    for I, (T, p) in res.items():
        N = Y - a[None, :]
        for i in range(4):
            N[i, i] = -a[i]
        vecs = measure(a, N, I)
        print(I, 'nvec', len(vecs), 'T', round(T, 4), 'rho>=', round(3 * T ** (1 / 3), 4), 'part', p)

#!/usr/bin/env python3
"""Exploration (not proof): the corner+star-saving inequality system of the
joint-gap-product report, evaluated exactly as a linear program for a given
gap matrix G, then minimised over admissible G.

G: 4x4, zero diagonal, positive off-diagonal, equal row sums S.
tree(G) = sum over in-trees prod G_ij^{-1} <= 64.
"""
import itertools, sys
import numpy as np
from scipy.optimize import linprog, minimize, differential_evolution

I4 = range(4)
EDGES = [(i, j) for i in I4 for j in I4 if i < j]
EIDX = {e: k for k, e in enumerate(EDGES)}

def trees():
    """All in-trees (arrows toward a root). Arrow j->i indexed (i,j)."""
    out = []
    for root in I4:
        others = [j for j in I4 if j != root]
        for parents in itertools.product(I4, repeat=3):
            ok = True
            par = {}
            for j, p in zip(others, parents):
                if p == j: ok = False; break
                par[j] = p
            if not ok: continue
            # check every vertex reaches root
            good = True
            for j in others:
                seen = set(); v = j
                while v != root:
                    if v in seen: good = False; break
                    seen.add(v); v = par[v]
                if not good: break
            if good:
                out.append([(par[j], j) for j in others])
    return out
TREES = trees()
assert len(TREES) == 64

def tree_sum(G):
    return sum(np.prod([1.0 / G[i, j] for (i, j) in t]) for t in TREES)

def Tm(G, m):
    i, j, k = [t for t in I4 if t != m]
    return G[i, j] * G[j, k] * G[k, i] + G[i, k] * G[k, j] * G[j, i]

def Lmat(G):
    L = np.zeros((4, 4))
    for i in I4:
        B = sum(1.0 / G[k, i] for k in I4 if k != i)
        J = sum(G[i, k] / G[k, i] for k in I4 if k != i)
        for j in I4:
            if j != i:
                L[i, j] = (1.0 / G[j, i]) * (2 * B - (J - 1) / G[i, j])
    return L

def lp_value(G, detail=False):
    S = G[0].sum()
    F = S * S - sum(G[i, j] * G[j, i] for (i, j) in EDGES)
    D = [3 * Tm(G, m) ** (1 / 3) for m in I4]
    L = Lmat(G)
    # variables: s_e (6).  minimise sum s  s.t.  sum_e s_e - sum_j rho_mj s_mj >= D_m - F
    A = []; b = []
    for m in I4:
        row = np.ones(6)
        Mx = max(L[m, j] for j in I4 if j != m)
        if Mx > 0:
            for j in I4:
                if j != m:
                    e = EIDX[(min(m, j), max(m, j))]
                    row[e] -= L[m, j] / Mx
        A.append(-row); b.append(-(D[m] - F))
        A.append(-np.ones(6)); b.append(-(D[m] - F))
    res = linprog(np.ones(6), A_ub=np.array(A), b_ub=np.array(b), bounds=[(0, None)] * 6, method='highs')
    if res.status != 0:
        return (np.inf, None) if detail else np.inf
    H = F + res.fun
    if detail:
        return H, dict(S=S, F=F, D=D, s=res.x, L=L, duals=res.ineqlin.marginals if hasattr(res, 'ineqlin') else None)
    return H

def decode(u):
    """u: 8 row-shape params in (0,1) -> shape matrix with unit row sums."""
    Pm = np.zeros((4, 4)); k = 0
    for i in I4:
        js = [j for j in I4 if j != i]
        a, b = u[k], u[k + 1]; k += 2
        w = np.array([a, (1 - a) * b, (1 - a) * (1 - b)])
        Pm[i, js] = w
    return Pm

def value(u, extra_scale=0.0, detail=False):
    u = np.clip(u, 1e-4, 1 - 1e-4)
    Pm = decode(u[:8])
    ts = tree_sum(Pm)               # scales as S^-3
    Smin = (ts / 64) ** (1 / 3)
    S = Smin * (1 + abs(extra_scale))
    return lp_value(S * Pm, detail)

if __name__ == '__main__':
    np.set_printoptions(precision=5, suppress=True, linewidth=140)
    # symmetric check
    G = np.ones((4, 4)) - np.eye(4)
    print('symmetric: tree', tree_sum(G), 'LP value', lp_value(G), ' expected 2c-3 =', 2 * 54 ** (1 / 3) - 3)
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 0
    f = lambda u: value(u[:8], u[8])
    res = differential_evolution(f, [(0.02, 0.98)] * 8 + [(0, 0.3)], seed=seed, maxiter=400, popsize=20, tol=1e-10, polish=False)
    r2 = minimize(f, res.x, method='Nelder-Mead', options={'xatol': 1e-10, 'fatol': 1e-12, 'maxiter': 20000, 'maxfev': 20000})
    x = r2.x if r2.fun < res.fun else res.x
    H, d = value(x[:8], x[8], detail=True)
    Pm = decode(np.clip(x[:8], 1e-4, 1 - 1e-4)); G = d['S'] * Pm
    g = np.exp(np.mean([np.log(G[i, j]) for i in I4 for j in I4 if i != j]))
    print('min over G of LP value:', H, ' -> 27/H =', 27 / H)
    print('S', d['S'], 'g', g, 'F', d['F'], 'D', np.array(d['D']), 'extra scale', x[8])
    print('G'); print(G); print('slacks', d['s']); print('L'); print(d['L'])
    np.save('worst_%d.npy' % seed, G)

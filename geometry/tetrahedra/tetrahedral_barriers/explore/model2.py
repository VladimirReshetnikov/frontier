#!/usr/bin/env python3
"""Exploration: corner+star savings system enlarged by all 65 arc groupings."""
import sys
import numpy as np
from scipy.optimize import linprog, minimize, differential_evolution
from model import I4, EDGES, EIDX, tree_sum, Tm, Lmat, decode
from groups65 import group_T, P64

def lp_value2(G, detail=False, use65=True):
    S = G[0].sum()
    F = S * S - sum(G[i, j] * G[j, i] for (i, j) in EDGES)
    D = [3 * Tm(G, m) ** (1 / 3) for m in I4]
    L = Lmat(G)
    T65 = group_T(G); D65 = 3 * T65.max() ** (1 / 3) if use65 else max(D)
    A = []; b = []
    for m in I4:
        row = np.ones(6)
        Mx = max(L[m, j] for j in I4 if j != m)
        if Mx > 0:
            for j in I4:
                if j != m:
                    row[EIDX[(min(m, j), max(m, j))]] -= L[m, j] / Mx
        A.append(-row); b.append(-(D[m] - F))
    A.append(-np.ones(6)); b.append(-(D65 - F))
    res = linprog(np.ones(6), A_ub=np.array(A), b_ub=np.array(b), bounds=[(0, None)] * 6, method='highs')
    if res.status != 0:
        return (np.inf, None) if detail else np.inf
    H = F + res.fun
    if detail:
        return H, dict(S=S, F=F, D=D, D65=D65, s=res.x, L=L, best=P64[int(np.argmax(T65))].tolist())
    return H

def value(u, extra, detail=False, use65=True):
    u = np.clip(u, 1e-4, 1 - 1e-4)
    Pm = decode(u)
    S = (tree_sum(Pm) / 64) ** (1 / 3) * (1 + abs(extra))
    return lp_value2(S * Pm, detail, use65)

if __name__ == '__main__':
    np.set_printoptions(precision=5, suppress=True, linewidth=140)
    seed = int(sys.argv[1])
    f = lambda u: value(u[:8], u[8])
    res = differential_evolution(f, [(0.02, 0.98)] * 8 + [(0, 0.3)], seed=seed, maxiter=500, popsize=20, tol=1e-10, polish=False)
    r2 = minimize(f, res.x, method='Nelder-Mead', options={'xatol': 1e-10, 'fatol': 1e-12, 'maxiter': 20000, 'maxfev': 20000})
    x = r2.x if r2.fun < res.fun else res.x
    H, d = value(x[:8], x[8], detail=True)
    G = d['S'] * decode(np.clip(x[:8], 1e-4, 1 - 1e-4))
    g = np.exp(np.mean([np.log(G[i, j]) for i in I4 for j in I4 if i != j]))
    print('seed', seed, 'min LP value with 65 groupings:', H, ' -> 27/H =', 27 / H)
    print('S', d['S'], 'g', g, 'F', d['F'], 'D', np.array(d['D']), 'D65', d['D65'], d['best'])
    print(G); print('slacks', d['s'])
    np.save('worst65_%d.npy' % seed, G)

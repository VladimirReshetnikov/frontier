#!/usr/bin/env python3
"""Exploration: 'tangent-corner' competitors.
For vertex m: fourth normal = tau*nu_m (exact support at q_m), tau = 1/max_j ell_mj;
star remainders r_j W_mj (r_j = 1 - tau*ell_mj >= 0) are assigned to any of the four
groups; the three triangle arcs form groups 1..3.  D_m^new = 3 * max_pattern |det|^(1/3).
Adversary LP:  H - tau_m sum_j ell_mj s_mj >= D_m^new (all m),  H >= D65,  H = F + sum s."""
import sys, itertools, numpy as np, warnings
warnings.filterwarnings('ignore')
from scipy.optimize import linprog, minimize
from model import I4, EDGES, EIDX, tree_sum, Tm, decode
from groups65 import group_T
from general import ell
from multistart import encode

def arcvec(G, i, j):
    v = np.zeros(4); v[i] = G[i, j]; v[j] = G[j, i]; return v
def det3(w1, w2, w3):
    M = np.array([w1[1:] - w1[0], w2[1:] - w2[0], w3[1:] - w3[0]])
    return abs(np.linalg.det(M))
PATTERNS = list(itertools.product(range(4), repeat=3))

def Dnew(G, EL, m):
    j, k, l = [t for t in I4 if t != m]
    Mx = max(EL[m, t] for t in (j, k, l))
    if Mx <= 0:
        return 3 * Tm(G, m) ** (1 / 3), 0.0, None
    tau = 1 / Mx
    rem = [(1 - tau * EL[m, t]) * arcvec(G, m, t) for t in (j, k, l)]
    base = [arcvec(G, k, l), arcvec(G, j, l), arcvec(G, j, k)]
    best = 0; bp = None
    for p in PATTERNS:
        w = [b.copy() for b in base]
        for r, g in zip(rem, p):
            if g < 3: w[g] = w[g] + r
        d = det3(*w)
        if d > best: best = d; bp = p
    return 3 * best ** (1 / 3), tau, bp

def lp3(G, detail=False, use65=True, usenew=True):
    S = G[0].sum(); F = S * S - sum(G[i, j] * G[j, i] for (i, j) in EDGES)
    EL = ell(G)
    A = []; b = []; info = []
    for m in I4:
        if usenew: Dv, tau, bp = Dnew(G, EL, m)
        else:
            Mx = max(EL[m, t] for t in I4 if t != m); tau = 1 / Mx if Mx > 0 else 0.0; Dv = 3 * Tm(G, m) ** (1 / 3); bp = None
        row = np.ones(6)
        for j in I4:
            if j != m: row[EIDX[(min(m, j), max(m, j))]] -= tau * EL[m, j]
        A.append(-row); b.append(-(Dv - F)); info.append((Dv, tau, bp))
    D65 = 3 * group_T(G).max() ** (1 / 3) if use65 else max(3 * Tm(G, m) ** (1 / 3) for m in I4)
    A.append(-np.ones(6)); b.append(-(D65 - F))
    res = linprog(np.ones(6), A_ub=np.array(A), b_ub=np.array(b), bounds=[(0, None)] * 6, method='highs')
    if res.status != 0: return (np.inf, None) if detail else np.inf
    H = F + res.fun
    if detail: return H, dict(S=S, F=F, info=info, D65=D65, s=res.x, EL=EL)
    return H

def val(u):
    u = np.clip(u, 1e-4, 1 - 1e-4); Pm = decode(u)
    return lp3((tree_sum(Pm) / 64) ** (1 / 3) * Pm)

if __name__ == '__main__':
    np.set_printoptions(precision=4, suppress=True, linewidth=140)
    n = int(sys.argv[1]); seed = int(sys.argv[2]); rng = np.random.default_rng(seed)
    starts = [encode(np.load(f)) for f in sys.argv[3:]]
    best = []
    for t in range(n + len(starts)):
        if t < len(starts): u0 = starts[t]
        else:
            G = np.exp(rng.normal(0, rng.choice([0.03, 0.1, 0.2, 0.35]), (4, 4))); np.fill_diagonal(G, 0); u0 = encode(G)
        r = minimize(val, u0, method='Nelder-Mead', options={'xatol': 1e-8, 'fatol': 1e-10, 'maxiter': 4000, 'maxfev': 4000})
        best.append((r.fun, r.x))
        if (t + 1) % 10 == 0:
            print(t + 1, 'lowest so far', sorted(round(b[0], 4) for b in best)[:6], flush=True)
    best.sort(key=lambda z: z[0])
    u = np.clip(best[0][1], 1e-4, 1 - 1e-4); Pm = decode(u); G = (tree_sum(Pm) / 64) ** (1 / 3) * Pm
    H, d = lp3(G, True)
    print('MIN', H, '27/H', 27 / H, 'S', d['S'], 'F', d['F'], 'D65', d['D65']); print(G); print('slacks', d['s']); print('info', d['info'])
    np.save('new_%d.npy' % seed, G)

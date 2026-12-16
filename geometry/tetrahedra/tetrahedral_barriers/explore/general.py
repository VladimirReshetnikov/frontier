#!/usr/bin/env python3
"""Exploration: general fractional competitors with tangent bundles.
Groups g=0..3:  w_g = sum_e theta[e,g] W_e.  Bundles tau[i,g] >= 0 need
theta[e,g] >= sum_{i in e} tau[i,g]*ell[i,e] for every edge e and group g.
Valid inequality:  H - sum_i (sum_g tau[i,g]) * sigma_i >= 3 D(theta)^(1/3),
sigma_i = sum_j ell_ij s_ij,  ell_ij = coefficient of W_ij in nu_i.
Cutting-plane evaluation of the adversary LP at a fixed G (numerical)."""
import sys, numpy as np, warnings
warnings.filterwarnings('ignore')
from scipy.optimize import linprog, minimize
from model import I4, EDGES, EIDX, Tm, Lmat
from groups65 import P64

def ell(G):
    """nu_i = b_i n_i - sum_j n_j/G_ij = sum_j ell_ij W_ij (unique)."""
    out = np.zeros((4, 4))
    for i in I4:
        js = [j for j in I4 if j != i]
        # coordinates in n-basis modulo sum n = 0: use representation with 4 coefficients, solve least squares on quotient
        Wm = np.zeros((3, 4))
        for a, j in enumerate(js):
            Wm[a, i] = G[i, j]; Wm[a, j] = G[j, i]
        nu = np.zeros(4); nu[i] = sum(1 / G[k, i] for k in js)
        for j in js: nu[j] = -1 / G[i, j]
        # solve sum_a c_a Wm[a] = nu + lam*1
        A = np.vstack([Wm, -np.ones(4)]).T
        sol = np.linalg.solve(A, nu)
        for a, j in enumerate(js): out[i, j] = sol[a]
    return out

def detT(theta, G):
    vec = np.zeros((6, 4))
    for n, (s, t) in enumerate(EDGES):
        vec[n, s] = G[s, t]; vec[n, t] = G[t, s]
    Gs = theta.T @ vec          # 4 groups x 4 coeffs
    M = Gs[:3, 1:] - Gs[:3, 0:1]
    return abs(np.linalg.det(M))

def best_competitor(G, EL, s, rng, starts=30, seeds=None):
    sig = np.array([sum(EL[i, j] * s[EIDX[(min(i, j), max(i, j))]] for j in I4 if j != i) for i in I4])
    def unpack(x):
        th = x[:24].reshape(6, 4); tau = x[24:].reshape(4, 4); return th, tau
    def obj(x):
        th, tau = unpack(x)
        return -(3 * max(detT(th, G), 1e-12) ** (1 / 3) + (tau.sum(axis=1) * sig).sum())
    cons = [{'type': 'eq', 'fun': lambda x: x[:24].reshape(6, 4).sum(axis=1) - 1}]
    def cap(x):
        th, tau = unpack(x); out = []
        for n, (i, j) in enumerate(EDGES):
            for g in range(4):
                out.append(th[n, g] - tau[i, g] * EL[i, j] - tau[j, g] * EL[j, i])
        return np.array(out)
    cons.append({'type': 'ineq', 'fun': cap})
    bnds = [(0, 1)] * 24 + [(0, 5)] * 16
    best = None
    init = list(seeds or [])
    for t in range(starts):
        if t < len(P64) and rng.random() < 0.6:
            p = P64[rng.integers(len(P64))]; th = np.zeros((6, 4))
            for e in range(6): th[e, p[e]] = 1
            th = 0.9 * th + 0.1 * rng.dirichlet(np.ones(4), 6)
        else:
            th = rng.dirichlet(np.ones(4) * 0.5, 6)
        init.append(np.concatenate([th.ravel(), rng.uniform(0, 0.2, 16)]))
    for x0 in init:
        try:
            r = minimize(obj, x0, bounds=bnds, constraints=cons, method='SLSQP', options={'maxiter': 200, 'ftol': 1e-10})
        except Exception:
            continue
        if not r.success: continue
        if np.abs(cons[0]['fun'](r.x)).max() > 1e-6 or cap(r.x).min() < -1e-6: continue
        if best is None or r.fun < best.fun: best = r
    th, tau = unpack(best.x)
    return 3 * detT(th, G) ** (1 / 3), tau.sum(axis=1), th, tau

def general_value(G, iters=25, seed=0, verbose=False):
    rng = np.random.default_rng(seed)
    EL = ell(G)
    S = G[0].sum(); F = S * S - sum(G[i, j] * G[j, i] for (i, j) in EDGES)
    cuts = []   # (Dval, t_i)
    # initial cuts: corners with star savings and 65 groupings handled by search; start with corners
    for m in I4:
        Mx = max(EL[m, j] for j in I4 if j != m)
        t = np.zeros(4)
        if Mx > 0: t[m] = 1 / Mx
        cuts.append((3 * Tm(G, m) ** (1 / 3), t))
    H = None
    for it in range(iters):
        A = []; b = []
        for Dv, t in cuts:
            row = np.ones(6)
            for i in I4:
                for j in I4:
                    if j != i: row[EIDX[(min(i, j), max(i, j))]] -= t[i] * EL[i, j]
            A.append(-row); b.append(-(Dv - F))
        res = linprog(np.ones(6), A_ub=np.array(A), b_ub=np.array(b), bounds=[(0, None)] * 6, method='highs')
        s = res.x; H = F + res.fun
        Dv, t, th, tau = best_competitor(G, EL, s, rng)
        sig = np.array([sum(EL[i, j] * s[EIDX[(min(i, j), max(i, j))]] for j in I4 if j != i) for i in I4])
        viol = Dv + (t * sig).sum() - H
        if verbose: print(' it', it, 'H', round(H, 5), 's', np.round(s, 3), 'violation', round(viol, 5), flush=True)
        if viol < 1e-5: break
        cuts.append((Dv, t))
    return H

if __name__ == '__main__':
    np.set_printoptions(precision=4, suppress=True, linewidth=140)
    for f in sys.argv[1:]:
        G = np.load(f)
        print(f); print(G)
        print(' general system value', general_value(G, verbose=True))
    G = np.ones((4, 4)) - np.eye(4)
    print('symmetric:', general_value(G, verbose=True), ' vs 2c-3 =', 2 * 54 ** (1 / 3) - 3)

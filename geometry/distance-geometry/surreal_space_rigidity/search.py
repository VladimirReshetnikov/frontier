#!/usr/bin/env python3
"""
Independent numerical search for closed chains of four cross steps
(supplement to Lemma 4.8 of "Rigidity of monomial distances in surreal three-space").

This program is NOT used in any proof.  It needs NumPy and SciPy.  Run:  python3 search.py

For every sequence of kinds (up to symmetry) and every sign vector with zero sum it looks for
real exponents p_0..p_3 such that the identity (7) of the paper,

        eta_0 delta_0(theta) + ... + eta_3 delta_3(theta) = 0,

holds at eleven sample values of theta in (0,1).  Solutions are found by nonlinear least
squares from random starting points.  Degenerate solutions (an exponent near 0, two equal
consecutive types, or two opposite points with the same type and direction) are discarded.
For each surviving solution the program records the sign vector and the pairs (i,j) of
positions with equal exponents.

Expected result, in agreement with Theorem B: solutions exist only for
    AABB  with p0 = p2 and p1 = p3                (family C')
    ABAE  with p1 = p3                            (family M, fixed points of one kind)
    ABEO  with p0 = p2                            (family M, one fixed point of kind O)
and for no sequence containing a same-kind step other than AABB.
"""
import itertools, math
import numpy as np
from scipy.optimize import least_squares

np.seterr(all='ignore')          # wild iterates of the solver are discarded below

def T(q): return q / np.sqrt(4 - q * q)
def C(q): return (2 - q * q) / (q * np.sqrt(4 - q * q))

thetas = np.array([0.05, 0.1, 0.17, 0.25, 0.35, 0.45, 0.55, 0.68, 0.8, 0.9, 0.96])

def delta(k1, p1, k2, p2, th=thetas):
    q1 = np.ones_like(th) if k1 == 'O' else th ** p1
    q2 = np.ones_like(th) if k2 == 'O' else th ** p2
    if k1 == k2:
        s = T(np.minimum(q1, q2)) * C(np.maximum(q1, q2))
    else:
        s = T(q1) * T(q2)
    return np.arcsin(np.clip(s, -1, 1))

def resid(p, kinds, eps):
    r = np.zeros_like(thetas)
    for j in range(4):
        r += eps[j] * delta(kinds[j], p[j], kinds[(j + 1) % 4], p[(j + 1) % 4])
    return r

def canon(kinds):
    best = None
    for perm in itertools.permutations('EAB'):
        m = dict(zip('EAB', perm)); m['O'] = 'O'
        k = [m[c] for c in kinds]
        for r in range(4):
            for refl in (False, True):
                kk = k[r:] + k[:r]
                if refl: kk = kk[::-1]
                s = ''.join(kk)
                if best is None or s < best: best = s
    return best

rng = np.random.default_rng(7)
patterns = sorted(set(canon(k) for k in itertools.product('OEAB', repeat=4) if k.count('O') <= 1))
signs = [s for s in itertools.product((1, -1), repeat=4) if sum(s) == 0 and s[0] == 1]
found = {}
for kinds in patterns:
    fam = set()
    for eps in signs:
        for trial in range(25):
            start = rng.uniform(0.3, 2.5, 4)
            res = least_squares(lambda p: resid(np.abs(p) + 1e-9, kinds, eps), start,
                                xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=200)
            p = np.abs(res.x) + 1e-9
            if np.max(np.abs(res.fun)) > 1e-11 or np.max(p) > 6: continue
            ok = True
            for j in range(4):
                if kinds[j] != 'O' and p[j] < 0.02: ok = False
                if kinds[j] == 'O': p[j] = 0
                k = (j + 1) % 4
                if kinds[j] == kinds[k] and abs(p[j] - p[k]) < 1e-4: ok = False
            if not ok: continue
            th = np.array([0.5])            # directions at theta = 1/2, to test simplicity
            D = [math.pi / 2 - delta(kinds[j], p[j], kinds[(j + 1) % 4], p[(j + 1) % 4], th)[0] for j in range(4)]
            phi = [0.0]
            for j in range(3): phi.append(phi[-1] + eps[j] * D[j])
            same = lambda i, j: (kinds[i] == kinds[j] and abs(p[i] - p[j]) < 1e-4
                                 and abs(math.remainder(phi[i] - phi[j], 2 * math.pi)) < 1e-6)
            if same(0, 2) or same(1, 3): continue
            eq = tuple((i, j) for i in range(4) for j in range(i + 1, 4) if abs(p[i] - p[j]) < 1e-4)
            fam.add((eps, eq))
    found[kinds] = fam
    print(kinds, sorted(fam), flush=True)

assert set(k for k in found if found[k]) == {'AABB', 'ABAE', 'ABEO'}
assert all(set(eq) >= {(0, 2), (1, 3)} for _, eq in found['AABB'])
assert all((1, 3) in eq for _, eq in found['ABAE'])
assert all((0, 2) in eq for _, eq in found['ABEO'])
print("search finished: only the families C' and M were found")

#!/usr/bin/env python3
"""Exact replay of sampled certificates (hypotheses of the vertex principle), including relation-weighted corners (kind 4).

Independent of tv2.cpp: everything is recomputed from the logged cell, the logged members
and the logged multipliers with exact rational arithmetic (fractions.Fraction).  The only
inexact step is the cube root, replaced by a rational lower bound.

usage: python3 replay.py certs.txt [more files]
"""
import sys, itertools
from fractions import Fraction as Fr

OTH = [[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]]
EDG = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
def eidx(i, j):
    if i > j: i, j = j, i
    return EDG.index((i, j))

# rooted spanning trees as lists of (parent, child)
TREES = []
for root in range(4):
    oth = [j for j in range(4) if j != root]
    for pp in itertools.product(range(4), repeat=3):
        if any(pp[t] == oth[t] for t in range(3)): continue
        par = {oth[t]: pp[t] for t in range(3)}; ok = True
        for t in oth:
            v = t; steps = 0
            while v != root and steps < 5: v = par[v]; steps += 1
            if v != root: ok = False
        if ok: TREES.append([(par[t], t) for t in oth])
assert len(TREES) == 64

def H(x): return Fr(float.fromhex(x))

def icbrt(n):
    """floor of the cube root of a nonnegative integer"""
    if n == 0: return 0
    x = 1 << ((n.bit_length() + 2) // 3)
    while True:
        y = (2 * x + n // (x * x)) // 3
        if y >= x: break
        x = y
    while x * x * x > n: x -= 1
    while (x + 1) ** 3 <= n: x += 1
    return x
def cbrt_lo(q):
    """rational lower bound of q^(1/3), q > 0, relative error below 2^-60"""
    assert q > 0
    k = 62
    n = (q.numerator << (3 * k)) // q.denominator
    return Fr(icbrt(n), 1 << k)

def det3(a):
    return (a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1])
            - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
            + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]))
def Tsigned(P, th):
    w = [[Fr(0)] * 4 for _ in range(3)]
    for e, (s, t) in enumerate(EDG):
        for g in range(3):
            c = th[e][g]
            if c != 0:
                w[g][s] += c * P[s][t]; w[g][t] += c * P[t][s]
    return det3([[w[g][k + 1] - w[g][0] for k in range(3)] for g in range(3)])
def fval(P): return 1 - sum(P[i][j] * P[j][i] for (i, j) in EDG)
def tree_and_grad(X):
    val = Fr(0); g = [[Fr(0)] * 4 for _ in range(4)]
    for tr in TREES:
        term = Fr(1)
        for (i, j) in tr: term /= X[i][j]
        val += term
        for (i, j) in tr: g[i][j] -= term / X[i][j]
    return val, g

def mat12(vals):
    M = [[Fr(0)] * 4 for _ in range(4)]; k = 0
    for i in range(4):
        for j in range(4):
            if i != j: M[i][j] = vals[k]; k += 1
    return M

def star_minorants(m, tri, cen):
    """exact minorants q^-_{tu}(v) of Lemma 7 at the 81 vertex tuples; returns dict (t,u) -> list"""
    r0 = [cen[m][a] for a in OTH[m]]; c0 = [cen[a][m] for a in OTH[m]]
    rv = [[tri[m][k][a] for a in range(3)] for k in range(3)]             # row m at its three vertices
    pos = [OTH[OTH[m][a]].index(m) for a in range(3)]
    cv = [[tri[OTH[m][a]][k][pos[a]] for k in range(3)] for a in range(3)]  # column entries
    rlo = [min(rv[k][a] for k in range(3)) for a in range(3)]; rhi = [max(rv[k][a] for k in range(3)) for a in range(3)]
    clo = [min(cv[a]) for a in range(3)]; chi_ = [max(cv[a]) for a in range(3)]
    for a in range(3):
        assert rlo[a] <= r0[a] <= rhi[a] and clo[a] <= c0[a] <= chi_[a] and clo[a] > 0 and rlo[a] > 0
    def chi_bounds(t, a):
        if a == t: return rlo[t], rhi[t]
        return 2 * rlo[t] - rhi[a], 2 * rhi[t] - rlo[a]
    Nlo = []
    for t in range(3):
        s = Fr(1)
        for a in range(3):
            lo, hi = chi_bounds(t, a)
            s += lo / chi_[a] if lo >= 0 else lo / clo[a]
        Nlo.append(s)
    assert all(x > 0 for x in Nlo), 'N lower bound not positive'
    def N0(t): return 1 + r0[t] / c0[t] + sum((2 * r0[t] - r0[a]) / c0[a] for a in range(3) if a != t)
    def gradN0(t):
        g = [Fr(0)] * 6
        g[t] = 1 / c0[t] + sum(2 / c0[a] for a in range(3) if a != t)
        for a in range(3):
            if a != t: g[a] = -1 / c0[a]
            chi0 = r0[t] if a == t else 2 * r0[t] - r0[a]
            g[3 + a] = -chi0 / c0[a] ** 2
        return g
    def Gam(t):
        G = [Fr(0)] * 6
        G[t] = 1 / clo[t] + sum(2 / clo[a] for a in range(3) if a != t)
        for a in range(3):
            if a != t: G[a] = 1 / clo[a]
            lo, hi = chi_bounds(t, a)
            G[3 + a] = max(abs(lo), abs(hi)) / clo[a] ** 2
        return G
    def eta(t, a):
        if a == t: return 1 / clo[t] ** 2 + sum(2 / clo[b] ** 2 for b in range(3) if b != t)
        return 1 / clo[a] ** 2
    out = {}
    for t in range(3):
        for u in range(3):
            if t == u: continue
            q0 = (c0[u] * r0[u] * N0(t)) / (c0[t] * r0[t] * N0(u))
            gt, gu = gradN0(t), gradN0(u); n0t, n0u = N0(t), N0(u)
            gam = [gt[k] / n0t - gu[k] / n0u for k in range(6)]
            gam[u] += 1 / r0[u]; gam[t] -= 1 / r0[t]; gam[3 + u] += 1 / c0[u]; gam[3 + t] -= 1 / c0[t]
            kap = [Fr(0)] * 6
            for a in range(3):
                lo_t, hi_t = chi_bounds(t, a); lo_u, hi_u = chi_bounds(u, a)
                mu_t = 1 if a == t else 3; mu_u = 1 if a == u else 3
                kap[3 + a] = (2 * max(-lo_t, 0) / (clo[a] ** 3 * Nlo[t]) + 2 * max(hi_u, 0) / (clo[a] ** 3 * Nlo[u])
                              + mu_t / (clo[a] ** 2 * Nlo[t]) + mu_u / (clo[a] ** 2 * Nlo[u]) + (1 / clo[u] ** 2 if a == u else 0))
                kap[a] = eta(t, a) / Nlo[t] + eta(u, a) / Nlo[u] + (1 / rlo[u] ** 2 if a == u else 0)
            G = Gam(t)
            vals = []
            for ks in itertools.product(range(3), repeat=4):          # ks[i] = vertex of row i  (row 0 slowest here)
                d = [rv[ks[m]][a] - r0[a] for a in range(3)] + [cv[a][ks[OTH[m][a]]] - c0[a] for a in range(3)]
                lin = sum(gam[k] * d[k] for k in range(6))
                om = (sum(kap[k] * d[k] ** 2 for k in range(6)) + sum(G[k] * abs(d[k]) for k in range(6)) ** 2 / Nlo[t] ** 2) / 2
                vals.append(q0 * (1 + lin - om))
            out[(t, u)] = vals
    return out


class IV:
    """closed interval with exact rational end points"""
    __slots__ = ('lo', 'hi')
    def __init__(self, lo, hi=None):
        self.lo = Fr(lo); self.hi = Fr(lo if hi is None else hi); assert self.lo <= self.hi
    def __add__(self, o): o = o if isinstance(o, IV) else IV(o); return IV(self.lo + o.lo, self.hi + o.hi)
    __radd__ = __add__
    def __neg__(self): return IV(-self.hi, -self.lo)
    def __sub__(self, o): o = o if isinstance(o, IV) else IV(o); return IV(self.lo - o.hi, self.hi - o.lo)
    def __rsub__(self, o): return IV(o) - self
    def __mul__(self, o):
        o = o if isinstance(o, IV) else IV(o); p = [self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi]
        return IV(min(p), max(p))
    __rmul__ = __mul__
    def __truediv__(self, o):
        o = o if isinstance(o, IV) else IV(o); assert o.lo > 0
        return self * IV(1 / o.hi, 1 / o.lo)

def corner_tables(m, a, tri, cen, V, fV, qmin):
    """relation-weighted corner (m; a): tables g(v), and savings on the three star arcs at the 81 vertex tuples.
       x_t = 1 + (lam - kap_t)/c_t,  kap_t = sum_{q != t} (a_q - 1) Pi[tau_t][tau_o],  lam = (sum_u r_u kap_u / c_u)/(sum_u r_u/c_u - 1)."""
    tau = OTH[m]
    assert all(0 < x <= 1 for x in a)
    al = [x - 1 for x in a]
    def box(i, j):
        p = OTH[i].index(j); vals = [tri[i][k][p] for k in range(3)]
        assert min(vals) <= cen[i][j] <= max(vals)
        return IV(min(vals), max(vals))
    r = [box(m, t) for t in tau]; c = [box(t, m) for t in tau]
    for u in range(3): assert c[u].lo > 0 and r[u].lo > 0
    def kap(get):
        out = []
        for t in range(3):
            s = IV(0)
            for q in range(3):
                if q != t: s = s + al[q] * get(tau[t], tau[3 - t - q])
            out.append(s)
        return out
    kt = kap(box)
    Q = IV(-1); num = IV(0)
    for u in range(3): Q = Q + r[u] / c[u]; num = num + (r[u] / c[u]) * kt[u]
    assert Q.lo > 0
    lt = num / Q
    # exact centre values
    r0 = [cen[m][t] for t in tau]; c0 = [cen[t][m] for t in tau]
    k0 = []
    for t in range(3): k0.append(sum(al[q] * cen[tau[t]][tau[3 - t - q]] for q in range(3) if q != t))
    Q0 = sum(r0[u] / c0[u] for u in range(3)) - 1; assert Q0 > 0
    l0 = sum(r0[u] / c0[u] * k0[u] for u in range(3)) / Q0
    X0 = [1 + (l0 - k0[t]) / c0[t] for t in range(3)]
    # gradient enclosures: list of (row, col, interval) for each t
    grads = []
    for t in range(3):
        g = []
        for u in range(3):
            dlr = (kt[u] - lt) / (c[u] * Q)
            dlc = r[u] * (lt - kt[u]) / (c[u] * c[u] * Q)
            g.append((m, tau[u], dlr / c[t]))
            gc = dlc / c[t]
            if u == t: gc = gc - (lt - kt[t]) / (c[t] * c[t])
            g.append((tau[u], m, gc))
            for q in range(3):
                if q != u:
                    o = 3 - u - q
                    gp = (r[u] / c[u]) * al[q] / Q
                    if u == t: gp = gp - al[q]
                    g.append((tau[u], tau[o], gp / c[t]))
        assert len(g) == 12 and len(set((i, j) for (i, j, _) in g)) == 12
        grads.append(g)
    xP = [[None] * 81 for _ in range(3)]; xM = [[None] * 81 for _ in range(3)]
    for t in range(3):
        for v, P in enumerate(V):
            up = X0[t]; dn = X0[t]
            for (i, j, g) in grads[t]:
                d = P[i][j] - cen[i][j]
                up += max(g.lo * d, g.hi * d); dn += min(g.lo * d, g.hi * d)
            xP[t][v] = up; xM[t][v] = dn
    xlo = [min(xM[t]) for t in range(3)]
    assert min(xlo) >= 0, 'x not nonnegative'
    gV = []
    for v, P in enumerate(V):
        C = Fr(0)
        for q in range(3):
            u = tau[(q + 1) % 3]; w = tau[(q + 2) % 3]
            C += a[q] * (P[u][w] * P[m][u] + P[w][u] * P[m][w] - P[u][w] * P[w][u])
        gV.append(fV[v] - C)
    sav = [[None] * 81 for _ in range(3)]
    for u in range(3):
        for v in range(81):
            x = Fr(1)
            for w in range(3):
                if w == u: continue
                ql = max(Fr(0), min(qmin[(u, w)]))
                x = min(x, 1 - xP[u][v] + xlo[w] * qmin[(u, w)][v] + ql * (xM[w][v] - xlo[w]))
            sav[u][v] = x
    return gV, sav

def replay(block):
    it = iter(block)
    R, Sa, Sb = [H(x) for x in next(it).split()[1:]]
    tri = []
    for i in range(4):
        v = [H(x) for x in next(it).split()]
        tri.append([[v[3 * k + a] for a in range(3)] for k in range(3)])
        for k in range(3): assert sum(tri[i][k]) == 1 and min(tri[i][k]) >= 0
    cen = mat12([H(x) for x in next(it).split()])
    X1 = mat12([H(x) for x in next(it).split()])
    lam = [H(x) for x in next(it).split()]
    be = [H(x) for x in next(it).split()]
    next(it)
    used = int(next(it))
    members = []
    for _ in range(used):
        a = next(it).split(); kind, m = int(a[0]), int(a[1]); y = H(a[2]); rho = [H(x) for x in a[3:6]]
        th = [H(x) for x in next(it).split()]; th = [[th[4 * e + g] for g in range(4)] for e in range(6)]
        if kind in (1, 2, 3):            # rebuild the star grouping with the exact remainder 1 - rho
            if kind == 3: rho = [Fr(1)] * 3
            new = [[Fr(0)] * 4 for _ in range(6)]
            j, k, l = OTH[m]
            new[eidx(k, l)][0] = Fr(1); new[eidx(j, l)][1] = Fr(1); new[eidx(j, k)][2] = Fr(1)
            for t in range(3):
                e = eidx(m, OTH[m][t]); assert th[e][3] == rho[t] and 0 <= rho[t] <= 1
                new[e][3] = rho[t]
                if rho[t] < 1:
                    g = [gg for gg in range(3) if th[e][gg] != 0]; assert len(g) == 1
                    new[e][g[0]] = 1 - rho[t]
            th = new
        if kind == 4:
            j, k, l = OTH[m]; new = [[Fr(0)] * 4 for _ in range(6)]
            new[eidx(k, l)][0] = rho[0]; new[eidx(j, l)][1] = rho[1]; new[eidx(j, k)][2] = rho[2]
            assert new == th
        else:
            for e in range(6): assert sum(th[e]) == 1 and min(th[e]) >= 0
        assert y > 0
        members.append((kind, m, y, rho, th))
    assert all(x >= 0 for x in lam) and Fr(3) <= Sa <= Sb <= R
    # vertex tuples
    V = []
    for ks in itertools.product(range(3), repeat=4):
        P = [[Fr(0)] * 4 for _ in range(4)]
        for i in range(4):
            for a, j in enumerate(OTH[i]): P[i][j] = tri[i][ks[i]][a]
        V.append(P)
    fV = [fval(P) for P in V]; assert min(fV) > 0
    fmax = max(fV)
    linX = []
    for X in (X1, cen):
        for i in range(4):
            for j in range(4):
                if i != j: assert X[i][j] > 0
        t0, g0 = tree_and_grad(X)
        linX.append([t0 + sum(g0[i][j] * (P[i][j] - X[i][j]) for i in range(4) for j in range(4) if i != j) for P in V])
    d = []; sav = []; gq = []
    mino = {}
    for (kind, m, y, rho, th) in members:
        Ts = [Tsigned(P, th) for P in V]
        sg = 1 if Ts[0] > 0 else -1
        assert all(sg * t > 0 for t in Ts), 'determinant changes sign'
        d.append([3 * cbrt_lo(sg * t) for t in Ts])
        s6 = [[Fr(0)] * 81 for _ in range(6)]
        if kind in (1, 2):
            if m not in mino: mino[m] = star_minorants(m, tri, cen)
            for t in range(3):
                e = eidx(m, OTH[m][t])
                for v in range(81):
                    x = rho[t]
                    for u in range(3):
                        if u != t: x = min(x, rho[u] * mino[m][(t, u)][v])
                    s6[e][v] = x
        gtab = None
        if kind == 4:
            if m not in mino: mino[m] = star_minorants(m, tri, cen)
            gtab, s3 = corner_tables(m, rho, tri, cen, V, fV, mino[m])
            j, k, l = OTH[m]
            for t, e in enumerate((eidx(k, l), eidx(j, l), eidx(j, k))):
                for v in range(81): s6[e][v] = 1 - rho[t]
            for t in range(3):
                e = eidx(m, OTH[m][t])
                for v in range(81): s6[e][v] = s3[t][v]
        gq.append(gtab)
        sav.append(s6)
    bt = [[sum(members[c][2] * sav[c][e][v] for c in range(used)) for v in range(81)] for e in range(6)]
    for e in range(6): assert be[e] <= min(bt[e]), 'b_e too large'
    # pieces of the interval of scales
    pieces = []
    if Sb * Sb * fmax <= R: pieces = [(Sa, True), (Sb, True)]
    else:
        # largest double S* in [Sa,Sb] with S*^2 fmax <= R, found by bisection on rationals (any such S* is admissible)
        lo, hi = Sa, Sb
        if Sa * Sa * fmax > R: pieces = [(Sa, False), (Sb, False)]
        else:
            for _ in range(80):
                mid = (lo + hi) / 2
                if mid * mid * fmax <= R: lo = mid
                else: hi = mid
            pieces = [(Sa, True), (lo, True), (lo, False), (Sb, False)]
    worst = None
    for ip, (S, A) in enumerate(pieces):
        p0 = 2 * (ip // 2); S0 = (pieces[p0][0] + pieces[p0 + 1][0]) / 2; linS = 2 * S0 * S - S0 * S0; assert linS > 0
        alpha = R - S * S * fmax if A else Fr(0)
        assert alpha >= 0
        for e in range(6):
            for v in range(81):
                g = sum(members[c][2] * (S * d[c][v] - R) for c in range(used))
                for c in range(used):
                    if gq[c] is not None:
                        gg = gq[c][v]; g += members[c][2] * (gg * linS if gg >= 0 else gg * S * S)
                g += alpha * (bt[e][v] - be[e]) + (be[e] * (R - S * S * fV[v]) if be[e] >= 0 else be[e] * (R - linS * fV[v]))
                g += lam[0] * (linX[0][v] - 64 * S ** 3) + lam[1] * (linX[1][v] - 64 * S ** 3)
                assert g > 0, 'Gamma not positive'
                if worst is None or g < worst: worst = g
    return float(worst), used

def main():
    tot = 0; mn = None; n4 = 0
    import os
    every = int(os.environ.get('EVERY', '1'))
    for fn in sys.argv[1:]:
        lines = [l.strip() for l in open(fn) if l.strip()]
        starts = [i for i, l in enumerate(lines) if l.startswith('CERT')] + [len(lines)]
        for a, b in list(zip(starts[:-1], starts[1:]))[::every]:
            w, used = replay(lines[a:b]); tot += 1
            n4 += any(l.startswith('4 ') for l in lines[a:b])
            mn = w if mn is None else min(mn, w)
    print('replayed', tot, 'certificates exactly (', n4, 'use relation-weighted corners ); smallest value of Gamma', mn)
    print('PASS')
if __name__ == '__main__':
    main()

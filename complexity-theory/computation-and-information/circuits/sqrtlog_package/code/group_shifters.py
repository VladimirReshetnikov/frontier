#!/usr/bin/env python3
"""
Checks of the identities behind Section 4.2 (other group actions), Propositions 4.4 and 4.5.
These are checks of algebraic identities on vectors and permutations; no Boolean
circuit is built here (the shifters themselves are tested in test_shifter*.py).

 1. Translation in an abelian group G of bounded exponent, computed as
        y = F^{-1}( F(x) * F(delta_g) )
    over a fixed finite field K containing the needed roots of unity
    (Proposition 4.4):  G = Z_2^k over F_3,  G = Z_3^k over F_7,
    G = Z_2 x Z_4 x Z_4 over F_5.  Checked for every g and random 0/1 data.
 2. The affine group AGL_1(p) acting on Z_p as two cyclic shifts
    (one of length p-1 in the discrete-log ordering, one of length p).
 3. PGL_2(p) acting on the projective line as translation, inversion,
    scaling, translation; it is sharply 3-transitive (order p(p^2-1)).
"""
import itertools, random
import numpy as np


def fourier_matrix(orders, p, roots):
    """Character table of Z_{d1} x ... x Z_{dr} over F_p; roots[d] = primitive d-th root of unity mod p."""
    elems = list(itertools.product(*[range(d) for d in orders]))
    F = np.zeros((len(elems), len(elems)), dtype=np.int64)
    for a, chi in enumerate(elems):
        for b, g in enumerate(elems):
            v = 1
            for d, c, e in zip(orders, chi, g):
                v = v * pow(roots[d], c * e, p) % p
            F[a, b] = v
    return elems, F


def check_abelian(orders, p, roots, trials=20, seed=0):
    rng = random.Random(seed)
    elems, F = fourier_matrix(orders, p, roots)
    N = len(elems)
    index = {g: i for i, g in enumerate(elems)}
    Ninv = pow(N, -1, p)
    Finv = np.zeros_like(F)                       # F^{-1} = N^{-1} * conj(F)^T ; conj = entrywise inverse
    for a in range(N):
        for b in range(N):
            Finv[b, a] = Ninv * pow(int(F[a, b]), -1, p) % p
    assert ((F @ Finv) % p == np.eye(N, dtype=np.int64)).all()
    for g in elems:
        delta = np.zeros(N, dtype=np.int64); delta[index[g]] = 1
        dhat = F @ delta % p
        for _ in range(trials):
            x = np.array([rng.randint(0, 1) for _ in range(N)], dtype=np.int64)
            y = Finv @ ((F @ x % p) * dhat % p) % p
            for h in elems:
                src = tuple((hi - gi) % d for hi, gi, d in zip(h, g, orders))
                assert y[index[h]] == x[index[src]]
    return N


def check_agl(p):
    g = next(g for g in range(1, p) if len({pow(g, j, p) for j in range(p - 1)}) == p - 1)
    dlog = {pow(g, j, p): j for j in range(p - 1)}
    rng = random.Random(p)
    for a in range(1, p):
        for b in range(p):
            x = [rng.randint(0, 1) for _ in range(p)]
            u = [x[pow(g, j, p)] for j in range(p - 1)]                     # fixed wiring
            s = dlog[a]
            v = [u[(j - s) % (p - 1)] for j in range(p - 1)]                # cyclic shift, length p-1
            w = [0] * p
            w[0] = x[0]
            for j in range(p - 1):
                w[pow(g, j, p)] = v[j]                                       # fixed wiring
            y = [w[(i - b) % p] for i in range(p)]                           # cyclic shift, length p
            for i in range(p):
                assert y[(a * i + b) % p] == x[i]
    return p * (p - 1)


def check_pgl(p):
    INF = p
    inv = lambda z: INF if z == 0 else (0 if z == INF else pow(z, -1, p))
    tr = lambda z, t: INF if z == INF else (z + t) % p
    sc = lambda z, t: INF if z == INF else (z * t) % p
    perms = set()
    for a, b, c, d in itertools.product(range(p), repeat=4):
        det = (a * d - b * c) % p
        if det == 0:
            continue
        def mobius(z):
            if z == INF:
                return INF if c == 0 else a * pow(c, -1, p) % p
            den = (c * z + d) % p
            return INF if den == 0 else (a * z + b) * pow(den, -1, p) % p
        if c == 0:
            dinv = pow(d, -1, p)
            comp = lambda z: tr(sc(z, a * dinv % p), b * dinv % p)
        else:
            cinv = pow(c, -1, p)
            comp = lambda z: tr(sc(inv(tr(z, d * cinv % p)), (-det * cinv * cinv) % p), a * cinv % p)
        img = tuple(mobius(z) for z in range(p + 1))
        assert img == tuple(comp(z) for z in range(p + 1))
        perms.add(img)
    assert len(perms) == p * (p * p - 1)
    # sharp 3-transitivity
    triples = {}
    for img in perms:
        triples.setdefault(img[:3], 0)
        triples[img[:3]] += 1
    assert len(triples) == (p + 1) * p * (p - 1) and set(triples.values()) == {1}
    return len(perms)


def main():
    for k in (1, 2, 3, 4, 5, 6):
        print(f"Z_2^{k} over F_3: N = {check_abelian([2]*k, 3, {2: 2})}, all translations correct")
    for k in (1, 2, 3, 4):
        print(f"Z_3^{k} over F_7: N = {check_abelian([3]*k, 7, {3: 2})}, all translations correct")
    print(f"Z_2 x Z_4 x Z_4 over F_5: N = {check_abelian([2, 4, 4], 5, {2: 4, 4: 2})}, all translations correct")
    for p in (3, 5, 7, 11, 13, 17):
        print(f"AGL_1({p}): {check_agl(p)} maps realised as two cyclic shifts")
    for p in (2, 3, 5, 7, 11):
        print(f"PGL_2({p}): {check_pgl(p)} Moebius maps = translation.inversion.scaling.translation; sharply 3-transitive")
    print("ALL GROUP-ACTION CHECKS PASSED")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Exact checks for the shifted predictor and full-rate Hermite repair.

Run with python3 check_repair.py. All finite-field operations are explicit.
The predictor tests enumerate all shifts, frequencies and contained windows
in the ranges printed. The repair tests fix deterministic lists of shifts,
check every frequency on every input basis vector, and compare all outputs.
Each frequency is treated separately. Clock realization and routing are
independent of these tests. No third-party libraries are needed.
"""
from itertools import product
from math import comb


def gf16_mul(a, b):
    """Polynomial basis over F_2 with modulus X^4 + X + 1."""
    ans = 0
    while b:
        if b & 1:
            ans ^= a
        b >>= 1
        a <<= 1
        if a & 16:
            a ^= 19
    return ans


class Field:
    def __init__(self, q, ell):
        assert q in (5, 7, 13, 16, 31) and ell in (2, 3) and (q-1) % ell == 0
        self.q = q
        self.char = 2 if q == 16 else q
        self.add = [[(a ^ b) if q == 16 else (a+b) % q
                     for b in range(q)] for a in range(q)]
        self.mul = [[gf16_mul(a, b) if q == 16 else a*b % q
                     for b in range(q)] for a in range(q)]
        self.neg = [self.add[a].index(0) for a in range(q)]
        self.inv = [None] + [self.mul[a].index(1) for a in range(1, q)]
        self.ell = ell
        # The radices here are prime, so a nonidentity root has full order.
        w = next(z for z in range(2, q) if self.power(z, ell) == 1)
        self.roots = [self.power(w, j) for j in range(ell)]
        assert len(set(self.roots)) == ell
        self.wminus = self.add[w][self.neg[1]]

    def power(self, a, e):
        value = 1
        for _ in range(e):
            value = self.mul[value][a]
        return value

    def sum(self, entries):
        total = 0
        for a in entries:
            total = self.add[total][a]
        return total

    def dot(self, x, y):
        assert len(x) == len(y)
        return self.sum(self.mul[a][b] for a, b in zip(x, y))


def binomial(n, h):
    """Integer binomial coefficient, including negative upper arguments."""
    return comb(n, h) if n >= 0 else (-1)**h * comb(h-n-1, h)


def predict(f, digits, shift, lo, hi):
    """Evaluate the truncated product digit by digit, without field division."""
    ell, p = f.ell, f.char
    d = hi-lo
    b = [(x+y) % ell for x, y in zip(digits, shift)]
    a = [binomial(-lo, h) % p for h in range(d+1)]
    for u in b:
        a = [f.sum(f.mul[a[h-j]][comb(u, j) % p]
                   for j in range(min(u, h)+1)) for h in range(d+1)]
    c = sum(b)
    assert a == [binomial(c-lo, h) % p for h in range(d+1)]
    value = 0
    for z in reversed(a):
        value = f.add[f.mul[f.wminus][value]][z]
    value = f.mul[value][f.roots[(lo-sum(shift)) % ell]]
    inside = lo <= c <= hi
    if inside:
        assert value == f.roots[sum(digits) % ell]
    return value, inside


def check_windows(q, ell, last):
    f = Field(q, ell)
    total = inside = 0
    for m in range(1, last+1):
        words = list(product(range(ell), repeat=m))
        for lo in range(m*(ell-1)+1):
            for hi in range(lo, m*(ell-1)+1):
                for digits, shift in product(words, repeat=2):
                    _, good = predict(f, digits, shift, lo, hi)
                    total += 1
                    inside += good
    print(f"F{q:<2d}  ell={ell}  m=1..{last}  tests={total:6d}  inside={inside:6d}")
    return total, inside


def identity(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def invert(f, matrix):
    """Gauss-Jordan elimination, also valid for the empty table."""
    n = len(matrix)
    a = [row + basis for row, basis in zip(matrix, identity(n))]
    for j in range(n):
        i = next(i for i in range(j, n) if a[i][j])
        a[i], a[j] = a[j], a[i]
        scale = f.inv[a[j][j]]
        a[j] = [f.mul[scale][x] for x in a[j]]
        for i in range(n):
            if i != j:
                coeff = f.neg[a[i][j]]
                a[i] = [f.add[x][f.mul[coeff][y]] for x, y in zip(a[i], a[j])]
    assert [row[:n] for row in a] == identity(n)
    return [row[n:] for row in a]


def hermite(f, z, x):
    """Return g(x) and D_z(x) from g(Y)-z = (Y-z)^2 D_z(Y)."""
    ell, p = f.ell, f.char
    # Evaluate g directly and D independently via the Taylor expansion at z.
    il = f.inv[ell % p]
    xm = f.add[f.power(x, ell)][f.neg[1]]
    gx = f.add[x][f.neg[f.mul[il][f.mul[x][xm]]]]
    delta = f.add[x][f.neg[z]]
    d = f.sum(f.mul[comb(ell+1, h) % p][
        f.mul[f.power(z, ell+1-h)][f.power(delta, h-2)]]
              for h in range(2, ell+2))
    d = f.mul[f.neg[il]][d]
    assert f.add[gx][f.neg[z]] == f.mul[f.power(delta, 2)][d]
    return gx, d


def check_repair(q, ell, m, w, lo, hi, stride):
    f = Field(q, ell)
    freq = list(product(range(ell), repeat=m))
    # Arithmetic progression in the lexicographic list, wrapping as needed.
    shifts = [freq[(i*stride+1) % len(freq)] for i in range(w)]
    assert w <= q and len(set(shifts)) == w
    cases = []
    for digits in freq:
        scalars = [predict(f, digits, shift, lo, hi) for shift in shifts]
        bad = [j for j, (_, good) in enumerate(scalars) if not good]
        cases.append((f.roots[sum(digits) % ell], [x for x, _ in scalars], bad))
    s = max(len(bad) for _, _, bad in cases)
    assert 0 < s < w
    h = [[f.power(i, j) for i in range(w)] for j in range(s)]
    checks = list(zip(*h))
    basis = identity(w)
    changed = mistakes = empty = 0
    for z, pred, bad in cases:
        n = len(bad)
        empty += n == 0
        inv = invert(f, [[row[i] for i in bad] for row in h[:n]])
        inv_t = list(zip(*inv))
        g, d = zip(*(hermite(f, z, x) for x in pred))
        for j, e_j in enumerate(basis):
            # Spectral table input is the pair HP e_j, H e_j.
            hx = checks[j]
            hpx = [f.mul[pred[j]][v] for v in hx]
            he = [f.add[a][f.neg[f.mul[z][b]]] for a, b in zip(hpx, hx)]
            recovered = [f.dot(row, he[:n]) for row in inv]
            assert recovered == [f.mul[e_j[i]][f.add[pred[i]][f.neg[z]]]
                                 for i in bad]
            scaled = [f.mul[d[i]][a] for i, a in zip(bad, recovered)]
            a = [f.dot(row, scaled) for row in inv_t] + [0]*(s-n)
            za = [f.mul[z][b] for b in a]
            # Lift the two returned columns independently.
            out = []
            for i, col in enumerate(checks):
                base = f.mul[g[i]][e_j[i]]
                correction = f.add[f.dot(col, za)][f.neg[f.mul[pred[i]][f.dot(col, a)]]]
                out.append(f.add[base][correction])
            assert out == [f.mul[z][t] for t in e_j]
            mistakes += pred[j] != z
            changed += g[j] != z
    assert mistakes and changed
    count = len(freq)*w
    print(f"F{q:<2d}  ell={ell}  m={m}  W={w:2d}  window={lo}..{hi}  "
          f"s={s:2d}  empty={empty:2d}  basis={count:4d}  repaired={changed:3d}")
    return count, changed, empty


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use python3 without -O so that the assertions run.")
    print("All contained integer windows and all frequency-shift pairs")
    a = [check_windows(*pars) for pars in
         [(5, 2, 5), (13, 2, 5), (7, 3, 3), (16, 3, 3)]]
    print("Hermite tables on deterministic shifts and all frequency-basis pairs")
    b = [check_repair(*pars) for pars in [
        (5, 2, 2, 4, 1, 1, 1), (13, 2, 4, 13, 1, 3, 5),
        (31, 2, 6, 23, 2, 4, 17), (7, 3, 3, 7, 1, 5, 5),
        (16, 3, 3, 16, 1, 5, 7), (16, 3, 4, 13, 2, 6, 11),
        (31, 3, 4, 25, 2, 6, 13)]]
    assert sum(row[2] for row in b)
    print(f"PASS  predictor={sum(t for t, _ in a)}  inside={sum(i for _, i in a)}"
          f"  basis={sum(t for t, _, _ in b)}  repaired={sum(c for _, c, _ in b)}")

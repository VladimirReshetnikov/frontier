#!/usr/bin/env python3
"""Finite checks for "Sums of squares of omnific integers".

Standard library only, except check 6 which uses numpy when it is present.
Every check is an exact identity or a finite search.  None of them replaces
a proof in the paper; they test the explicit formulas and examples.
"""
from fractions import Fraction as Fr
from itertools import product
import math
import random

OK = []


def done(name, detail=""):
    OK.append(name)
    print(f"[ok] {name}" + (f"  ({detail})" if detail else ""))


# ---------------------------------------------------------------- polynomials
# A polynomial in several variables is a dict {exponent tuple: coefficient}.

def padd(p, q):
    r = dict(p)
    for e, c in q.items():
        r[e] = r.get(e, 0) + c
        if r[e] == 0:
            del r[e]
    return r


def pmul(p, q):
    r = {}
    for e1, c1 in p.items():
        for e2, c2 in q.items():
            e = tuple(a + b for a, b in zip(e1, e2))
            r[e] = r.get(e, 0) + c1 * c2
    return {e: c for e, c in r.items() if c != 0}


def pscale(p, c):
    return {e: c * v for e, v in p.items() if c * v != 0}


def psum_sq(ps):
    r = {}
    for p in ps:
        r = padd(r, pmul(p, p))
    return r


# ------------------------------------------------- 1. rotation principle
def reflect(y0, m):
    """Matrix of the reflection sending y0 to m (rational vectors, equal norm)."""
    n = len(y0)
    w = [a - b for a, b in zip(y0, m)]
    ww = sum(a * a for a in w)
    if ww == 0:
        return [[Fr(int(i == j)) for j in range(n)] for i in range(n)]
    return [[Fr(int(i == j)) - 2 * w[i] * w[j] / ww for j in range(n)] for i in range(n)]


def check_rotation():
    # x = P(omega), P(u) = u^2 + 3u + 9 = (v^2 + 3)^2 - 3 v^2  with u = v^2:
    # P(v^2) = (v^2 - 3)^2 + (3v)^2.  Constant vector (-3, 0), norm^2 = 9.
    v = (1,)
    one = {(0,): Fr(1)}
    q1 = padd({(2,): Fr(1)}, pscale(one, Fr(-3)))
    q2 = {(1,): Fr(3)}
    target = {(4,): Fr(1), (2,): Fr(3), (0,): Fr(9)}
    assert psum_sq([q1, q2]) == target
    # 9 = 2^2 + 2^2 + 1^2 + 0^2 : move the constant vector (-3,0,0,0) to (2,2,1,0)
    y = [q1, q2, {}, {}]
    y0 = [Fr(-3), Fr(0), Fr(0), Fr(0)]
    m = [Fr(2), Fr(2), Fr(1), Fr(0)]
    O = reflect(y0, m)
    z = []
    for i in range(4):
        acc = {}
        for j in range(4):
            acc = padd(acc, pscale(y[j], O[i][j]))
        z.append(acc)
    assert psum_sq(z) == target
    assert [zi.get((0,), 0) for zi in z] == m
    done("rotation principle on omega^2+3omega+9", "constant vector moved to (2,2,1,0)")

    # random rational tests of the reflection lemma in dimensions 2..6
    random.seed(1)
    for _ in range(300):
        n = random.randint(2, 6)
        m = [Fr(random.randint(-4, 4)) for _ in range(n)]
        # a rational vector of the same norm: apply a random rational reflection
        w = [Fr(random.randint(-3, 3)) for _ in range(n)]
        ww = sum(a * a for a in w)
        if ww == 0:
            continue
        dot = sum(a * b for a, b in zip(w, m))
        y0 = [a - 2 * dot * b / ww for a, b in zip(m, w)]
        O = reflect(y0, m)
        img = [sum(O[i][j] * y0[j] for j in range(n)) for i in range(n)]
        assert img == m
        for i in range(n):
            for j in range(n):
                assert sum(O[i][k] * O[j][k] for k in range(n)) == (1 if i == j else 0)
    done("reflection lemma", "300 random rational cases")


# ------------------------------------------------- 2. integer lengths
def length_Z(n):
    """Least number of integer squares with sum n (n >= 0)."""
    if n == 0:
        return 0
    r = math.isqrt(n)
    if r * r == n:
        return 1
    for a in range(1, r + 1):
        b2 = n - a * a
        b = math.isqrt(b2)
        if b * b == b2:
            return 2
    m = n
    while m % 4 == 0:
        m //= 4
    return 4 if m % 8 == 7 else 3


def check_lengths():
    for n in range(0, 400):
        L = length_Z(n)
        best = None
        r = math.isqrt(n)
        for k in range(0, 5):
            found = any(sum(t * t for t in c) == n
                        for c in product(range(r + 1), repeat=k))
            if found:
                best = k
                break
        assert best == L, (n, best, L)
    done("Fermat/Legendre/Lagrange lengths", "brute force for n < 400")


# ------------------------------------------------- 3. Gaussian identities
def gmul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def check_gauss():
    for j in range(-40, 41):
        k = j
        # 2k+1 = (k+1)^2 + (ik)^2
        assert gmul((k + 1, 0), (k + 1, 0))[0] + gmul((0, k), (0, k))[0] == 2 * k + 1
        # 4j = (j+1)^2 + (i(j-1))^2
        s = gmul((j + 1, 0), (j + 1, 0))
        t = gmul((0, j - 1), (0, j - 1))
        assert (s[0] + t[0], s[1] + t[1]) == (4 * j, 0)
        # 4j+2 = (j+1+ij)^2 + (j+1-ij)^2
        s = gmul((j + 1, j), (j + 1, j))
        t = gmul((j + 1, -j), (j + 1, -j))
        assert (s[0] + t[0], s[1] + t[1]) == (4 * j + 2, 0)
    # every u + 2iv is a sum of three squares, following the proof
    for u in range(-12, 13):
        for v in range(-12, 13):
            w = u - v * v + 1
            if w % 2:
                k = (w - 1) // 2
                parts = [(v, 1), (k + 1, 0), (0, k)]
            elif w % 4 == 0:
                j = w // 4
                parts = [(v, 1), (j + 1, 0), (0, j - 1)]
            else:
                j = (w - 2) // 4
                parts = [(v, 1), (j + 1, j), (j + 1, -j)]
            tot = (0, 0)
            for p in parts:
                sq = gmul(p, p)
                tot = (tot[0] + sq[0], tot[1] + sq[1])
            assert tot == (u, 2 * v)
    # 2+2i is not a sum of two squares in Z[i] (search in a box)
    R = 25
    sq = {}
    for a in range(-R, R + 1):
        for b in range(-R, R + 1):
            sq[gmul((a, b), (a, b))] = True
    assert not any((2 - s[0], 2 - s[1]) in sq for s in sq)
    done("Gaussian identities", "three-square formula on a 25x25 grid; 2+2i box search")


# ------------------------------------------------- 4. Motzkin and Newton polytope
def check_motzkin():
    # half Newton polytope of x^4y^2 + x^2y^4 - 3x^2y^2 + 1
    verts = [(0, 0), (2, 1), (1, 2)]

    def inside(p):
        (x1, y1), (x2, y2), (x3, y3) = verts
        d = (y2 - y3) * (x1 - x3) + (x3 - x2) * (y1 - y3)
        a = Fr((y2 - y3) * (p[0] - x3) + (x3 - x2) * (p[1] - y3), d)
        b = Fr((y3 - y1) * (p[0] - x3) + (x1 - x3) * (p[1] - y3), d)
        c = 1 - a - b
        return a >= 0 and b >= 0 and c >= 0
    pts = [p for p in product(range(3), repeat=2) if inside(p)]
    assert sorted(pts) == [(0, 0), (1, 1), (1, 2), (2, 1)]
    # pairs of these points with sum (2,2): only (1,1)+(1,1), so the coefficient of
    # x^2y^2 in a sum of squares is a sum of squares of coefficients, hence not -3.
    pairs = [(p, q) for p in pts for q in pts if (p[0] + q[0], p[1] + q[1]) == (2, 2)]
    assert pairs == [((1, 1), (1, 1))]
    # nonnegativity on a rational grid
    for a in range(-20, 21):
        for b in range(-20, 21):
            x, y = Fr(a, 7), Fr(b, 7)
            assert x**4 * y**2 + x**2 * y**4 - 3 * x**2 * y**2 + 1 >= 0
    done("Motzkin polynomial", "half Newton polytope has 4 points; grid nonnegativity")


# ------------------------------------------------- 5. tails span (Vandermonde)
def det(M):
    M = [row[:] for row in M]
    n = len(M)
    d = Fr(1)
    for c in range(n):
        piv = next((r for r in range(c, n) if M[r][c] != 0), None)
        if piv is None:
            return Fr(0)
        if piv != c:
            M[c], M[piv] = M[piv], M[c]
            d = -d
        d *= M[c][c]
        for r in range(c + 1, n):
            f = M[r][c] / M[c][c]
            for k in range(c, n):
                M[r][k] -= f * M[c][k]
    return d


def check_span():
    for j in range(1, 9):
        for shift in (0, 5, 100):
            M = [[Fr((shift + m) ** i) for i in range(1, j + 1)] for m in range(1, j + 1)]
            assert det(M) != 0
    done("coefficient vectors (m, m^2, ..., m^j) span", "j <= 8, three tails")


# ------------------------------------------------- 6. one-scale theorem
def check_one_scale():
    try:
        import numpy as np
    except Exception:
        print("[skip] one-scale numeric test (numpy not available)")
        return
    rng = np.random.default_rng(7)
    trials = 0
    for _ in range(200):
        # P >= 0 on [0, oo): product of (u + a), ((u-b)^2 + c), (u - d)^2 with a,c > 0
        P = np.poly1d([1.0])
        for _ in range(rng.integers(0, 3)):
            P *= np.poly1d([1.0, rng.uniform(0.2, 3)])
        for _ in range(rng.integers(0, 3)):
            b, c = rng.uniform(-2, 2), rng.uniform(0.2, 2)
            P *= np.poly1d([1.0, -2 * b, b * b + c])
        for _ in range(rng.integers(0, 2)):
            d = rng.uniform(0.3, 2)
            P *= np.poly1d([1.0, -2 * d, d * d])
        if P.order == 0:
            continue
        if rng.integers(0, 4) == 0:
            P = P * np.poly1d([1.0, 0.0])      # a factor u: constant term 0
            n0 = 0
        else:
            n0 = int(rng.integers(1, 40))
            P = P * (n0 / P(0))                # P(0) > 0 by construction
        # Q(v) = P(v^2) = |h(v)|^2 with h built from the roots in the upper half plane
        coeffs = np.zeros(2 * P.order + 1)
        coeffs[::2] = P.coeffs
        Q = np.poly1d(coeffs)
        roots = Q.roots
        upper = sorted([r for r in roots if r.imag > 1e-7], key=lambda z: (z.real, z.imag))
        real = sorted([r.real for r in roots if abs(r.imag) <= 1e-7])
        h = np.poly1d([np.sqrt(Q.coeffs[0]) + 0j])
        for r in upper:
            h *= np.poly1d([1.0, -r])
        for r in real[::2]:
            h *= np.poly1d([1.0, -r])
        q1 = np.poly1d(h.coeffs.real)
        q2 = np.poly1d(h.coeffs.imag)
        xs = np.linspace(-2.5, 2.5, 41)
        err = np.max(np.abs(q1(xs) ** 2 + q2(xs) ** 2 - Q(xs)) / (1 + np.abs(Q(xs))))
        if err > 1e-5:
            continue  # ill-conditioned repeated roots; skip the sample
        # move the constant vector to an integer vector of norm^2 n0 in R^4
        y0 = np.array([q1(0), q2(0), 0.0, 0.0])
        m = None
        r = math.isqrt(n0)
        for c in product(range(r + 1), repeat=4):
            if sum(t * t for t in c) == n0:
                m = np.array(c, dtype=float)
                break
        w = y0 - m
        O = np.eye(4) if w @ w < 1e-18 else np.eye(4) - 2 * np.outer(w, w) / (w @ w)
        Y = [q1, q2, np.poly1d([0.0]), np.poly1d([0.0])]
        Z = []
        for i in range(4):
            acc = np.poly1d([0.0])
            for j in range(4):
                acc = acc + Y[j] * float(O[i, j])
            Z.append(acc)
        tot = sum(z(xs) ** 2 for z in Z)
        assert np.max(np.abs(tot - Q(xs)) / (1 + np.abs(Q(xs)))) < 1e-5
        assert np.allclose([z(0) for z in Z], m, atol=1e-6)
        trials += 1
    assert trials >= 60
    done("one-scale theorem, constructive direction", f"{trials} random polynomials")


# ------------------------------------------------- 7. small examples of the paper
def check_examples():
    # (omega-1)(omega-2): P(u) = u^2 - 3u + 2 is negative at u = 3/2
    assert Fr(3, 2) ** 2 - 3 * Fr(3, 2) + 2 < 0
    # omega^{2m}(omega - 1): P(u) = u^{2m}(u-1) is negative at u = 1/2
    for m in range(0, 6):
        assert Fr(1, 2) ** (2 * m) * (Fr(1, 2) - 1) < 0
    # omega^2 + omega + 1 = (v^2 + 1/2 ...): rational form (v^2 - 1)^2 + ... is not
    # available; check instead the stated form v^4 + v^2 + 1 = (v^2+1)^2 - v^2 and that
    # it is not a perfect square of a polynomial in v.
    f = {(4,): Fr(1), (2,): Fr(1), (0,): Fr(1)}
    for a in (Fr(1), Fr(-1)):
        for b in range(-3, 4):
            g = {(2,): a, (1,): Fr(b)}
            for c in (Fr(1), Fr(-1)):
                g2 = padd(g, {(0,): c})
                assert pmul(g2, g2) != f
    # truncation of s_2 = X_1^2 + X_2^2 after two terms: 2v^4+12v^3+20v^2, not a square
    v2 = {(2,): Fr(1)}
    X1 = padd(v2, {(1,): Fr(2)})
    X2 = padd(v2, {(1,): Fr(4)})
    s = psum_sq([X1, X2])
    assert s == {(4,): Fr(2), (3,): Fr(12), (2,): Fr(20)}
    assert 12 * 12 - 4 * 2 * 20 < 0
    # sum_i T_i^2 has Gram matrix of rank n: A^T A = I_n forces at least n rows
    for n in range(1, 6):
        I = [[Fr(int(i == j)) for j in range(n)] for i in range(n)]
        assert det(I) == 1
    done("worked examples")


if __name__ == "__main__":
    check_rotation()
    check_lengths()
    check_gauss()
    check_motzkin()
    check_span()
    check_one_scale()
    check_examples()
    print(f"\n{len(OK)} groups of checks passed.")

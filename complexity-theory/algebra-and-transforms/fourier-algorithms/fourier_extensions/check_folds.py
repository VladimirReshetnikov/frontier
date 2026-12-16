"""Check reflection folds of cyclic Fourier transforms for orders 1 to 64.

Run python3 check_folds.py with assertions enabled. Each order uses an
auxiliary prime field with a primitive 8m-th root of unity. These finite
checks illustrate the formulas. They do not replace a proof over C.
"""
from math import isqrt


def phases(m):
    """Return a prime p and a table for exp(2 pi i a/(8m)) modulo p."""
    h = 8*m
    p = h + 1
    while any(p % d == 0 for d in range(2, isqrt(p)+1)):
        p += h
    for a in range(2, p):
        z = pow(a, (p-1)//h, p)
        table = [pow(z, j, p) for j in range(h)]
        if len(set(table)) == h:
            return p, lambda k: table[k % h]
    raise AssertionError("Missing primitive root")


def check(n, ell, c, b):
    # m is the period after folding, 2u = c mod 2, 2v = b.
    # All centered labels z,w below are doubled to keep exponents integral.
    m, a = n//ell, c % 2
    p, e = phases(m)
    half = (p+1)//2

    def labels(u2, v2):
        return range(u2, m+1-v2, 2)

    def folded(rows, cols):
        def entry(w, z):
            weight = 1 if z in (0, m) else 2
            return weight * half * (e(2*z*w) + e(-2*z*w)) % p
        return [[entry(w, z) for z in cols] for w in rows]

    Z, W = labels(a, b), labels(b, a)
    assert len(Z) == len(W)
    T, U = folded(W, Z), folded(Z, W)
    for j, z in enumerate(Z):
        # Expand one orbit vector in the original n coordinates.
        x = [0]*n
        for sign in (-1, 1):
            for t in range(ell):
                r = ((c + sign*z)//2 + t*m) % n
                assert x[r] in (0, (-1)**(b*t))
                x[r] = (-1)**(b*t)
        assert all(x[i] == x[(c-i) % n] and
                   x[(i+m) % n] == (-1)**b*x[i] for i in range(n))
        F = [sum(x[r]*e((8//ell)*r*k) for r in range(n)) % p for k in range(n)]
        assert all(F[k] == 0 for k in range(n) if (2*k-ell*b) % (2*ell))
        for k, w in enumerate(W):
            assert F[ell*w//2] * e(-2*c*w) % p == ell*T[k][j] % p
        for i, row in enumerate(U):
            assert sum(r*t[j] for r, t in zip(row, T)) % p == m*(i == j)

    if a != b and m % 2:
        R = range(0, m+1, 2)
        base = folded(R, R)
        for k, w in enumerate(W):
            for j, z in enumerate(Z):
                i, h = (m-w if b else w)//2, (m-z if a else z)//2
                assert T[k][j] == (-1)**(i*a+h*b)*base[i][h] % p
    elif a != b:
        # DCT-II. The opposite direction follows from U T = m I.
        C = T if a else U
        for k, row in enumerate(C):
            for j, value in enumerate(row):
                r = j//2 if j % 2 == 0 else -(j+1)//2
                h = 4*k + 16*r*k
                assert value == (e(h) + e(-h)) % p
    elif not a or m % 2:
        # T diag(q) T = G diag(q)^(-1) T diag(q)^(-1).
        scale = m+1 if not a and m % 2 else 1
        q = lambda z: e(scale*z*z)
        G = sum(q(z) for z in range(a, 2*m, 2)) % p
        assert G
        for i, w in enumerate(W):
            for j, z in enumerate(Z):
                t = sum(T[i][r]*q(s)*T[r][j] for r, s in enumerate(Z))
                assert (q(z)*q(w)*t - G*T[i][j]) % p == 0
    else:
        # DCT-IV by pairing output k with L-1-k, where L = m/2.
        for k, row in enumerate(T):
            for j, value in enumerate(row):
                r = j//2 if j % 2 == 0 else -(j+1)//2
                assert (value + e(2*m)*T[-1-k][j])*half % p == e((8*r+2)*(2*k+1))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    count = 0
    for n in range(1, 65):
        for c in range(min(n, 2)):
            for ell, b in [(1, 0)] + ([(2, 0), (2, 1)] if n % 2 == 0 else []):
                check(n, ell, c, b)
                count += 1
    print(f"Checked {count} folds of orders 1 through 64 over prime fields.")

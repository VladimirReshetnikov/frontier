"""Finite check of the corrected m-row stride embedding (study 362, Lemma 5.1).

Over GF(P) with random X~, Y~: builds F (m x 3q, q = m*q0) and the
candidate shift-Popov basis, then checks (1) every row is an order-sigma
approximant, (2) the shift-Popov axioms, (3) deg det = m*sigma (the
Beckermann--Labahn criterion), (4) the product readout. It also checks the short rectangular case with zero padding and odd orders.
"""
import random
P = 10007

def trim(a):
    while a and a[-1] % P == 0: a.pop()
    return a
def add(a, b):
    n = max(len(a), len(b)); return trim([((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)) % P for i in range(n)])
def neg(a): return [(-x) % P for x in a]
def mul(a, b):
    if not a or not b: return []
    r = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b): r[i+j] = (r[i+j] + x*y) % P
    return trim(r)
def mono(k): return [0]*k + [1]
def shift(a, k): return trim([0]*k + list(a)) if a else []
def deg(a): return len(trim(list(a))) - 1
def modz(a, k): return trim(list(a[:k]))
def rnd(D): return trim([random.randrange(P) for _ in range(D)])
def ev(a, x):
    r = 0
    for c in reversed(a): r = (r*x + c) % P
    return r

def detmod(M):
    n = len(M); M = [r[:] for r in M]; d = 1
    for c in range(n):
        piv = next((r for r in range(c, n) if M[r][c]), None)
        if piv is None: return 0
        if piv != c: M[c], M[piv] = M[piv], M[c]; d = -d
        d = d*M[c][c] % P; inv = pow(M[c][c], P-2, P)
        for r in range(c+1, n):
            f = M[r][c]*inv % P
            if f:
                for k in range(c, n): M[r][k] = (M[r][k] - f*M[c][k]) % P
    return d % P

def poly_det_degree(Pm, bound):
    xs = list(range(1, bound+2)); ys = [detmod([[ev(e, x) for e in row] for row in Pm]) for x in xs]
    # Newton interpolation, then degree
    coef = ys[:]; n = len(xs)
    for j in range(1, n):
        for i in range(n-1, j-1, -1):
            coef[i] = (coef[i]-coef[i-1]) * pow((xs[i]-xs[i-j]) % P, P-2, P) % P
    poly = []
    for i in range(n-1, -1, -1):
        poly = add(mul(poly, [(-xs[i]) % P, 1]), [coef[i]])
    return deg(poly)

def run(m, q0, D, seed):
    random.seed(seed)
    q = m*q0; n = 3*q; sig = 4*q0*D
    u = lambda c: (c-1) % m           # row of carrier c (0-based)
    t = lambda c: (c-1)//m            # slot of carrier c
    qp = q - m                        # product columns c = 1..q-m (t(c) <= q0-2)
    X = [[rnd(D) for c in range(qp)] for r in range(q)]   # q x (q-m)
    Y = [[rnd(D) for r in range(q)] for i in range(q)]    # q x q
    vec = lambda: [[] for _ in range(m)]
    a = {}
    for c in range(1, q+1):
        v = vec(); v[u(c)] = mono(2*D*t(c)); a[c] = v
    for r in range(1, q+1):
        v = vec(); v[u(r)] = mono(2*D*(q0 + t(r)))
        for c in range(1, qp+1): v[u(c)] = add(v[u(c)], shift(X[r-1][c-1], 2*D*t(c)+D))
        a[q+r] = v
    b = {}
    for i in range(1, q+1):
        v = vec()
        for r in range(1, q+1): v[u(r)] = add(v[u(r)], shift(Y[i-1][r-1], 2*D*(q0+t(r))))
        b[i] = v
    cols = [a[j] for j in range(1, 2*q+1)] + [b[i] for i in range(1, q+1)]
    Pm = [[[] for _ in range(n)] for _ in range(n)]
    # top rows
    for c in range(1, q+1):
        Pm[c-1][c-1] = mono(2*D)
        if t(c) < q0-1: Pm[c-1][c+m-1] = [P-1]
        else:
            r0 = u(c)+1; Pm[c-1][q+r0-1] = [P-1]
            for cc in range(1, qp+1): Pm[c-1][cc-1] = add(Pm[c-1][cc-1], shift(X[r0-1][cc-1], D))
    for r in range(1, q+1):
        row = Pm[q+r-1]; row[q+r-1] = mono(2*D)
        if t(r) < q0-1: row[q+r+m-1] = [P-1]
        for c in range(1, qp+1):
            row[c+m-1] = add(row[c+m-1], neg(shift(X[r-1][c-1], D)))
            if t(r) < q0-1: row[c-1] = add(row[c-1], shift(X[r+m-1][c-1], D))
    # bottom rows
    C = [[[] for c in range(qp)] for i in range(q)]
    for i in range(q):
        for c in range(qp):
            for r in range(q): C[i][c] = add(C[i][c], mul(Y[i][r], X[r][c]))
    for i in range(1, q+1):
        row = Pm[2*q+i-1]; row[2*q+i-1] = [1]
        for r in range(1, q+1): row[q+r-1] = neg(Y[i-1][r-1])
        for c in range(1, qp+1):
            lo, hi = C[i-1][c-1][:D], C[i-1][c-1][D:]
            row[c-1] = add(row[c-1], shift(trim(list(lo)), D))     # z^D V_{i,c}
            row[c+m-1] = add(row[c+m-1], trim(list(hi)))           # U_{i,c+m}
    # (1) approximants
    for k, row in enumerate(Pm):
        for uu in range(m):
            s = []
            for j in range(n): s = add(s, mul(row[j], cols[j][uu]))
            assert modz(s, sig) == [], ('not an approximant', k, uu)
    # (2) shift-Popov axioms
    sh = [0]*(2*q) + [sig]*q
    for k, row in enumerate(Pm):
        best = max(range(n), key=lambda j: (deg(row[j]) + sh[j] if row[j] else -10**9, j))
        assert best == k and row[k][-1] == 1, ('pivot', k)
        for kk in range(n):
            if kk != k: assert deg(Pm[kk][k]) < deg(row[k]), ('column degree', k, kk)
    # (3) deg det
    dd = poly_det_degree(Pm, m*sig + 2)
    assert dd == m*sig, (dd, m*sig)
    # (4) readout
    for i in range(1, q+1):
        for c in range(1, qp+1):
            p = lambda j: Pm[2*q+i-1][j-1]
            Vic = p(c)[D:]; Uicm = p(c+m)[:D]
            assert add(trim(list(Vic)), shift(trim(list(Uicm)), D)) == C[i-1][c-1]
    return n, sig, qp

def check_short(m, n, sigma, seed):
    """Verify the padded transposed block, including odd orders."""
    random.seed(seed)
    h, D = min(m, n//2), sigma//2
    assert 0 < h <= m and 2*h <= n
    X, Y = ([[rnd((D+1)//2) for j in range(h)] for i in range(h)] for _ in range(2))
    F = [[[] for _ in range(n)] for _ in range(m)]
    B = [[[] for _ in range(n)] for _ in range(n)]
    for i in range(n):
        B[i][i] = mono(2*D if i < h else 0)
    for i in range(h):
        for j in range(h):
            F[i][j] = shift(add([1] if i == j else [], shift(X[j][i], D)), sigma-2*D)
            F[i][h+j] = shift(Y[j][i], sigma-2*D)
            product = []
            for k in range(h):
                product = add(product, mul(Y[i][k], X[k][j]))
            B[h+i][j] = add(neg(Y[i][j]), shift(product, D))
            assert deg(B[h+i][j]) < 2*D and B[h+i][j][D:] == product
    for row in B:
        for equation in F:
            value = []
            for a, b in zip(row, equation):
                value = add(value, mul(a, b))
            assert not modz(value, sigma)
    assert poly_det_degree(B, 2*D*h) == 2*D*h


def verify():
    for m, n in [(2, 2), (3, 5), (3, 6), (2, 7), (2, 11)]:
        for sigma in (66, 67):
            check_short(m, n, sigma, 113*n+sigma)
    print("  Padded square blocks, even and odd orders passed")
    for (m, q0, D) in [(1, 2, 2), (1, 3, 2), (2, 2, 2), (2, 3, 2), (3, 2, 1), (3, 2, 3), (2, 2, 3)]:
        for seed in range(3):
            n, sig, qp = run(m, q0, D, seed)
        print(f'  m={m} q0={q0} D={D}: n={n}, order {sig}, product {m*q0}x{m*q0} by {m*q0}x{qp}: ok')


if __name__ == "__main__":
    verify()

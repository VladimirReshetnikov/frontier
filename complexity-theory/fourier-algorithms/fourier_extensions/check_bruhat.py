"""Finite checks of the two-torus FFT for SL(2,q). Python 3.9+, no packages.

    python3 check_bruhat.py                 # q = 2, 3, 4, 5, 7, 8, 9
    python3 check_bruhat.py 4 5             # a smaller run

Elements of F_q are integers for prime q or polynomial coefficients in base p for q = 4, 8, 9.
The complex constants are replaced by roots and square roots modulo a
prime P congruent to 1 modulo 8q(q^2 - 1). All checks in this finite
field are exact. They test examples, not the theorem in characteristic 0.
The direct sums below implement the *values* of the small Fourier transforms,
without any fast algorithm or timing claim.
"""
import sys
from itertools import product
from math import isqrt


def prime(n):
    return n > 1 and all(n % i for i in range(2, isqrt(n) + 1))


def coefficient_field(q):
    step = 8 * q * (q*q - 1)
    modulus = step + 1
    while not prime(modulus):
        modulus += step
    factors = [d for d in range(2, step + 1) if step % d == 0 and prime(d)]
    for a in range(2, modulus):
        b = pow(a, (modulus - 1) // step, modulus)
        if all(pow(b, step // d, modulus) != 1 for d in factors):
            return modulus, lambda k: pow(b, step // k, modulus)
    raise AssertionError("No primitive root found")


def small_field(q):
    F = range(q)
    if q in (4, 8):
        p = 2
        polynomial = {4: 0b111, 8: 0b1011}[q]

        def times(a, b):
            t = 0
            while b:
                if b & 1:
                    t ^= a
                b >>= 1
                a <<= 1
                if a >= q:
                    a ^= polynomial
            return t
        plus = lambda a, b: a ^ b
    elif q == 9:
        # a + 3b represents a + b*i modulo i^2+1 in characteristic three.
        p = 3
        def plus(x, y):
            return (x%3+y%3)%3 + 3*((x//3+y//3)%3)
        def times(x, y):
            a, b, c, d = x%3, x//3, y%3, y//3
            return (a*c-b*d)%3 + 3*((a*d+b*c)%3)
    elif prime(q):
        p = q
        plus = lambda a, b: (a+b) % q
        times = lambda a, b: a*b % q
    else:
        raise ValueError("This small example code supports primes and 4, 8, 9.")
    A = [[plus(a, b) for b in F] for a in F]
    M = [[times(a, b) for b in F] for a in F]
    neg = [row.index(0) for row in A]
    inv = [None] + [M[a].index(1) for a in F[1:]]
    return A, M, neg, inv, p


def check(q):
    F = range(q)
    A, M, neg, inv, p = small_field(q)
    P, root = coefficient_field(q)
    # The constant coefficient of a field element is an F_p-linear functional.
    psi = [pow(root(p), a % p, P) for a in F]
    assert sum(psi) % P == 0
    square_root = {1: 1}
    for k in {2, q-1, q+1}:
        square_root[k] = next(x for x in range(1, P) if x*x % P == k)
    assert square_root[1] == 1

    def dot(a, b, c, d):
        return A[M[a][b]][M[c][d]]

    def mul(g, h):
        a,b,c,d = g
        e,f,j,k = h
        return dot(a,e,b,j), dot(a,f,b,k), dot(c,e,d,j), dot(c,f,d,k)

    def reverse(g):
        a,b,c,d = g
        return d, neg[b], neg[c], a

    def u(x):
        return 1, x, 0, 1

    def h(t):
        return t, 0, 0, inv[t]

    I = u(0)
    w = (0, 1, neg[1], 0)
    gens = [w] + [u(x) for x in F[1:]] + [h(t) for t in F[1:]]
    cells = {}
    for x,t in product(F, F[1:]):
        g = mul(u(x), h(t))
        cells[g] = x,t,None
        for y in F:
            cells[mul(mul(g,w),u(y))] = x,t,y
    n = len(cells)
    assert n == q*(q*q-1)
    assert all(mul(g, reverse(g)) == I for g in cells)
    f = {g: (17*i**3 + 13*i + 23) % P for i,g in enumerate(cells)}
    big = [(c, f[g]) for g,c in cells.items() if c[2] is not None]
    hat = {(i,j,k): sum(a * psi[A[dot(x,i,y,j)][M[t][k]]]
                        for (x,t,y),a in big) % P
           for i,j,k in product(F, repeat=3)}
    tri = {(t,i): sum(f[mul(u(x),h(t))] * psi[M[x][i]] for x in F) % P
           for t,i in product(F[1:],F)}

    def mm(X, Y):
        columns = list(zip(*Y))
        return [[sum(a*b for a,b in zip(row,col)) % P for col in columns]
                for row in X]

    # Start with the trivial representation.
    degrees = [1]
    reg = dict.fromkeys(cells, 1)
    recovered = dict.fromkeys(cells, sum(f.values()) % P)

    def verify(D, block):
        d = len(block)
        degrees.append(d)
        assert D[I] == [[int(i == j) for j in range(d)] for i in range(d)]
        direct = [[sum(f[g]*D[g][i][j] for g in cells) % P for j in range(d)]
                  for i in range(d)]
        assert direct == block
        for g,X in D.items():
            for s in gens:
                assert mm(X, D[s]) == D[mul(g,s)]
            reg[g] += d * sum(X[i][i] for i in range(d))
            recovered[reverse(g)] += d*sum(X[i][j]*block[j][i]
                                            for i,j in product(range(d),repeat=2))

    # For each nonzero weight pair, check the two sheets at all traces,
    # the missing constant coefficient, and the fold under the central sign.
    count = {(a,b): [0]*q for a,b in product(F[1:],repeat=2)}
    dc = {}
    for eps in (1,-1):
        # Quadratic algebra F[alpha], alpha^2 = r alpha - s.
        if eps == 1:
            r,s = 1,0
        else:
            r,s = next((a,b) for a,b in product(F,repeat=2)
                       if all(A[M[x][x]][b] != M[a][x] for x in F))

        def times(v,z):
            a,b = v
            c,d = z
            bd = M[b][d]
            return A[M[a][c]][neg[M[s][bd]]], A[dot(a,d,b,c)][M[r][bd]]

        def bar(v):
            a,b = v
            return A[a][M[r][b]],neg[b]

        def Q(v):
            return times(v,bar(v))[0]

        def polar(v,z):
            a,b = times(v,bar(z))
            return A[A[a][a]][M[r][b]]

        E = list(product(F,repeat=2))
        m = q-eps
        for generator in E:
            if Q(generator) == 1:
                T = [(1,0)]
                for _ in range(m-1):
                    T.append(times(T[-1],generator))
                if len(set(T)) == m:
                    break
        assert set(T) == {z for z in E if Q(z) == 1}
        locate, orbits = {}, {}
        for v in E:
            if v not in locate:
                orbit = [times(z,v) for z in T]
                orbits[v] = len(set(orbit))
                for j,z in enumerate(orbit):
                    locate.setdefault(z,(v,j))
        assert len(orbits) == q+1+eps
        gauss = eps*pow(q,-1,P) % P
        free = {Q(v):v for v in orbits if Q(v)}
        sheets = {}
        for a,b in count:
            va, vb = free[a], free[b]
            values = []
            roots = [t for t in F[1:] if M[M[t][t]][a] == b]
            for z in T:
                zv = times(z,vb)
                trace = polar(va,zv)
                count[a,b][trace] += 1
                hits = [t for t in roots if times((t,0),va)==zv]
                double_root = M[trace][trace]==M[M[A[1][1]][A[1][1]]][M[a][b]]
                assert len(hits) == int(double_root)
                values.append((gauss*hat[a,b,trace] +
                               sum(tri[t,a] for t in hits)) % P)
            assert sum(hat[a,b,r0] for r0 in F) % P == 0
            if eps == 1:
                dc[a,b] = sum(values) % P
            else:
                assert sum(values) % P == dc[a,b]
            sheets[a,b] = values

        for k in range(1 if eps == 1 else 0, m//2 + 1):
            theta = [pow(root(m),k*j,P) for j in range(m)]
            reps = [v for v in orbits if k == 0 or orbits[v] == m]
            d = len(reps)
            idx = range(d)
            norms = [Q(v) for v in reps]
            assert d == (q if k == 0 else q+eps)

            def scalar(a,b):
                return (gauss * square_root[orbits[a]] * square_root[orbits[b]]
                        * pow(m,-1,P)) % P

            def entry(a,b,values):
                return scalar(a,b)*sum(theta[-j]*values[polar(a,times(z,b))]
                                       for j,z in enumerate(T)) % P

            W = [[entry(a,b,psi) for b in reps] for a in reps]
            # Check against W on the entire quadratic plane, including the
            # coordinate at zero when zero is absent from the theta basis.
            for v in E:
                a,l = locate[v]
                for j,b in enumerate(reps):
                    lhs = gauss*square_root[orbits[b]]*pow(m,-1,P)*sum(
                        theta[-h0]*psi[polar(v,times(z,b))] for h0,z in enumerate(T))
                    rhs = (W[reps.index(a)][j]*theta[-l]*pow(square_root[orbits[a]],-1,P)
                           if a in reps else 0)
                    assert (lhs-rhs) % P == 0

            def monomial(c):
                return [(reps.index(a),theta[l]) for a,l in map(locate.get,
                        (c(v) for v in reps))]

            H = {t:monomial(lambda v: times((inv[t],0),v)) for t in F[1:]}
            D = {}
            for g,(x,t,y) in cells.items():
                X = [[0]*d for _ in idx]
                for i,(a,c) in enumerate(H[t]):
                    coef = c*psi[M[x][norms[a]]]
                    if y is None:
                        X[a][i] = coef % P
                    else:
                        X[a] = [coef*W[i][j]*psi[M[y][norms[j]]] % P for j in idx]
                D[g] = X
            block = [[entry(a,b,[hat[Q(a),Q(b),l] for l in F]) for b in reps]
                     for a in reps]
            for t in F[1:]:
                for j,(i,c) in enumerate(H[t]):
                    block[i][j] = (block[i][j]+c*tri[t,norms[i]]) % P

            for i,j in product(idx,repeat=2):
                a,b = norms[i],norms[j]
                if a and b:
                    vals = sheets[a,b]
                    assert sum(theta[-r0]*v for r0,v in enumerate(vals))%P == block[i][j]
                    if p != 2:
                        for sign in (1,-1):
                            sector = sum(theta[-r0]*(v+sign*vals[r0-m//2])
                                         for r0,v in enumerate(vals))
                            assert sector % P == (1+sign*(-1)**k)*block[i][j] % P
            if k and 2*k == m:
                # Reflection has entries +/-1. A pair of exchanged axes uses
                # two orthogonal columns, with a common factor 1/sqrt(2).
                J = monomial(bar)
                for sign in (1,-1):
                    rows = []
                    for i,(j,c) in enumerate(J):
                        v = [0]*d
                        if i == j and c == sign % P:
                            v[i] = 1
                        elif i < j:
                            v[i] = pow(square_root[2],-1,P)
                            v[j] = sign*c*v[i] % P
                        else:
                            continue
                        rows.append(v)
                    assert len(rows)*2 == d
                    cols = list(zip(*rows))
                    part = {g:mm(rows,mm(X,cols)) for g,X in D.items()}
                    for g in gens:
                        assert mm(D[g],cols) == mm(cols,part[g])
                    verify(part,mm(rows,mm(block,cols)))
            else:
                verify(D,block)

    assert all(vals == [2]*q for vals in count.values())
    assert sum(d*d for d in degrees) == n
    assert all(reg[g] % P == n*(g == I) % P for g in cells)
    assert all(recovered[g] % P == n*f[g] % P for g in cells)
    print(f"q={q}, P={P}, |G|={n}, degrees={sorted(degrees)}: passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    for order in map(int,sys.argv[1:] or (2,3,4,5,7,8,9)):
        check(order)

"""Exact checks for period_heights.tex, using Python 3.10 or newer.
All calculations use integers or fractions. No transcendence test is made.
"""
from fractions import Fraction as Q
from itertools import permutations, product
from math import gcd, factorial
from random import Random

def elimination(mat, invert=False):
    a = [list(map(Q, row)) for row in mat]
    n, m = len(a), len(a[0])
    if invert:
        assert m == n
        for i, row in enumerate(a):
            row.extend(Q(int(i == j)) for j in range(n))
    r, d = 0, Q(1)
    for col in range(m):
        j = next((j for j in range(r, n) if a[j][col]), None)
        if j is None:
            continue
        if j != r:
            a[r], a[j] = a[j], a[r]
            d *= -1
        pivot = a[r][col]
        d *= pivot
        a[r] = [x / pivot for x in a[r]]
        for j in range(n):
            if j != r and a[j][col]:
                t = a[j][col]
                a[j] = [x - t*y for x, y in zip(a[j], a[r])]
        r += 1
    if invert:
        assert r == n
        return [row[n:] for row in a]
    return r, d if r == m == n else Q(0)

def rank(a):
    return elimination(a)[0]

def det(a):
    return elimination(a)[1]

def mul(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)]
            for row in a]

def swap(a):
    n = len(a)//2
    return [row[n:] + row[:n] for row in a[n:] + a[:n]]

def check_volume():
    rng = Random(472917)
    def sample(m):
        return [[rng.randint(-6, 6) for _ in range(m)] for _ in range(m)]
    def invertible(m):
        while True:
            a = sample(m)
            if det(a):
                return a
    count = 0
    for d in range(1, 5):
        n = 2*d
        for _ in range(25):
            a, b = invertible(n), invertible(n)
            # tau exchanges the two embeddings and flips the Hodge blocks.
            for g, t in ((a, swap(b)), (b, swap(a))):
                vol = det([g[i][:d] + t[i][d:] for i in range(n)])
                p = mul(elimination(t, True), g)
                assert vol == det(t)*det([row[:d] for row in p[:d]])
                count += 1
            def diagonal_blocks():
                m, k = invertible(d), invertible(d)
                return [row + [0]*d for row in m] + [[0]*d + row for row in k]
            g, h = diagonal_blocks(), diagonal_blocks()
            v = det([g[i][:d] + swap(h)[i][d:] for i in range(n)])
            w = det([h[i][:d] + swap(g)[i][d:] for i in range(n)])
            assert v*w == (det([r[:d] for r in g[:d]]) *
                           det([r[:d] for r in h[:d]]))**2
            # Recover the quadratic coefficient by polynomial interpolation.
            a, b = sample(d), sample(d)
            I = [[int(i == j) for i in range(d)] for j in range(d)]
            vals = []
            for t in range(n+1):
                z = [u + [t*x for x in v] for u, v in zip(I, b)]
                z += [[t*x for x in v] + u for u, v in zip(I, a)]
                vals.append([det(z)])
            powers = [[t**j for j in range(n+1)] for t in range(n+1)]
            coeff = mul(elimination(powers, True), vals)
            ba = mul(b, a)
            assert coeff[2][0] == -sum(ba[i][i] for i in range(d))
    print("Paired volume identities:", count, "blocks, 100 Levi squares, 100 quadratic coefficients")

def check_average():
    for d in range(1, 6):
        samples = list(product((0, 1), repeat=d))
        count = 0
        for perm in permutations(range(d)):
            for flips in samples:
                # s(i,b)=(perm(i), b xor flips[i]), rho flips every bit.
                hits = sum(phi[perm[i]] == (phi[i] ^ flips[i])
                           for phi in samples for i in range(d))
                psi = sum(1-2*flips[i] for i in range(d) if perm[i] == i)
                assert 2*hits == (d+psi)*len(samples)
                count += 1
        assert count == factorial(d)*2**d
        print("CM dimension", d, "signed permutations:", count)

def check_gamma():
    for N in list(range(2, 33))+[36,40,42,45,48,60,72,84]:
        us = [u for u in range(1, N) if gcd(u, N)==1]
        # 2N h_{a/N} has integer entries.
        H = [[N-2*((a*pow(u,-1,N)) % N) for u in us]
             for a in range(1,N)]
        r = rank(H)
        assert r == len(us)//2 and rank(H+[[1]*len(us)]) == r+1
        assert all(all(x == -y for x, y in zip(H[a-1], H[N-a-1]))
                   for a in range(1, N))
        if N in [2,3,4,5,8,12,23,24,60,84]:
            print("Level", N, "Hurwitz rank", r, "gamma with pi", r+1)

def check_twists():
    # S3 times three independent C2 factors, with rho flipping all three.
    # Check the decomposition and the separation from all 1-d characters.
    elts = list(product(permutations(range(3)), product((1,-1), repeat=3)))
    def parity(p):
        return (-1)**sum(p[i] > p[j] for i in range(3) for j in range(i+1,3))
    twists = []
    for i in range(3):
        row = []
        for p, signs in elts:
            fixed = sum(j == x for j, x in enumerate(p))
            eps = signs[i]
            full_fixed = sum(p[j]==j and b*eps==b
                             for j in range(3) for b in (-1,1))
            bar_fixed = sum(p[j]==j and -b*eps==b
                            for j in range(3) for b in (-1,1))
            diff = (full_fixed-bar_fixed)//2 - eps
            assert diff == (fixed-1)*eps
            row.append(diff)
        twists.append(row)
    linear = [[parity(p)**a*s[0]**b*s[1]**c*s[2]**d for p,s in elts]
              for a,b,c,d in product((0,1),repeat=4)]
    chars = linear + twists
    for i, x in enumerate(chars):
        for j, y in enumerate(chars):
            assert sum(a*b for a,b in zip(x,y)) == len(elts)*int(i==j)
    assert rank(chars)==19
    print("Cubic twists on S3 x C2^3: rank 19 including 16 abelian characters")

def check_cyclotomic():
    # Coefficients are in increasing degree. Recover Phi_n exactly.
    def multiply(a, b):
        c = [0]*(len(a) + len(b) - 1)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                c[i+j] += x*y
        return c
    def quotient(p, q):
        assert q[-1] == 1 and len(p) >= len(q)
        rem = p[:]
        r = [0]*(len(p) - len(q) + 1)
        for i in reversed(range(len(r))):
            r[i] = rem[i+len(q)-1]
            for j, y in enumerate(q):
                rem[i+j] -= r[i]*y
        assert not any(rem) and multiply(r, q) == p
        return r
    limit = 60
    phi, minus, plus = {}, [], []
    def factor_row(p):
        row = []
        for d in range(1, limit+1):
            if d in p:
                row.append(1)
            else:
                row.append(0)
        return row
    for n in range(1, limit+1):
        divisors = [d for d in range(1, n+1) if n % d == 0]
        p = [-1] + [0]*(n-1) + [1]
        for d in divisors[:-1]:
            p = quotient(p, phi[d])
        phi[n] = p
        minus.append(factor_row(divisors))
    for n in range(1, limit//2+1):
        divisors = [d for d in phi if (2*n) % d == 0 and n % d]
        p = [1] + [0]*(n-1) + [1]
        for d in divisors:
            p = quotient(p, phi[d])
        assert p == [1]
        v = factor_row(divisors)
        assert [a+b for a,b in zip(v, minus[n-1])] == minus[2*n-1]
        plus.append(v)
    assert rank(minus) == rank(minus+plus) == limit
    print("Cyclotomic divisors: rank 60 for 60 differences and 30 sums")

if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    check_volume()
    check_average()
    check_gamma()
    check_twists()
    check_cyclotomic()
    print("All finite checks passed.")

"""Finite examples for the complexity theory manuscripts. Run with Python 3.10+ and assertions enabled.

Uses only the standard library. No research programs are imported. The source equality check reads two local TeX files.
Tests exemplify specific identities and counterexamples, not asymptotic theorems.
"""
from pathlib import Path
from collections import deque, defaultdict
from fractions import Fraction as F
from itertools import combinations, product, permutations
from math import prod


def check_interpolation():
    base = Path(__file__).resolve().parent / 'algebra-and-transforms' / 'discrete-logarithms' / 'binary-logarithms' / 'paper'
    assert (base / 'interpolation.tex').read_bytes() == (base / 'bundles' / 'interpolation.tex').read_bytes()
    return '34   Interpolation sources agree'


def check_counts():
    vertices = range(16)
    degree = [int(x in (0, 15)) for x in vertices]
    assert [x for x in vertices if x and degree[x] == 1] == [15]
    assert sum(x > 0 and degree[x] != 2 for x in vertices) == 15
    assert sum(x[0] for x in product((0, 1), repeat=4)) == 8
    assert sum(x[0] for x in product((0, 1), repeat=1)) == 1
    for mask in range(256):
        edges = [(0, 1)] + [(2*i+2, 2*i+3) for i in range(8) if mask >> i & 1]
        assert len(set(sum(edges, ()))-{0}) == 1+2*mask.bit_count()
        assert len({v for u, v in edges}) == 1+mask.bit_count()
    return '32   LEAF 15 vs 1, free inputs 8 vs 1, 256 endpoint reductions'


def check_automata():
    h = 3
    n = 2*h
    stay = tuple(range(n))
    cmds = {'I': stay, 'E': tuple(i ^ 1 for i in stay),
            'O': tuple(i if i in (0, n-1) else i+(-1)**(i+1) for i in stay),
            'X': (1, 0)+stay[2:]}
    words = {stay: ''}
    queue = deque([stay])
    while queue:
        perm = queue.popleft()
        for c, f in cmds.items():
            p = tuple(f[j] for j in perm)
            if p not in words:
                words[p] = words[perm]+c
                queue.append(p)
    assert len(words) == 720

    def conj(i, j, c):
        p = next(t for t in words if t[i] == 0 and t[j] == 1)
        return words[p]+c+words[p][::-1]  # involutory generators

    arrows = [conj(i, j+h, 'F') for i in range(h) for j in range(h)]
    suffix = ''.join(conj(i, h, 'D') for i in range(h))+words[stay[h:]+stay[:h]]
    size = sum(map(len, arrows))+len(suffix)
    for mask in range(1 << (h*h)):
        word = ''.join(a for j, a in enumerate(arrows) if mask >> j & 1)+suffix
        word = word.ljust(size, 'I')
        for i in range(h):
            paths = [i]
            for c in word:
                if c == 'D':
                    paths = [x for x in paths if x]
                elif c == 'F':
                    paths += [1]*paths.count(0)
                else:
                    paths = [cmds[c][x] for x in paths]
            assert sorted(paths) == [j for j in range(h) if mask >> (h*i+j) & 1]
    assert size > 1 and cmds['I'][0] == 0
    return f'31/57   All 512 relations, h = 3, padded length {3*size} bits'


def check_transvection():
    for q in (2, 3, 5, 7):
        for c in range(q):
            for f in range(q):
                # Rows of g - I at r = -1 in the degenerate locus.
                a = [[1, 0, -1], [f, 0, c], [1, 0, -1]]
                assert a[0][0] % q and all(a[i][1] == 0 for i in range(3))
                square = [[sum(a[i][k]*a[k][j] for k in range(3)) % q
                           for j in range(3)] for i in range(3)]
                assert (not any(map(any, square))) == ((f+c) % q == 0)
                assert (a[1][2]+a[1][0]) % q == (f+c) % q
        assert ((q-1)*(q*q-1)+(q-1)) == q*q*(q-1)
    return '88   Nonidentity square-zero displacement, primes 2, 3, 5, 7'


def check_graphs():
    a = [('B', 0), ('B', 0), ('A', 0), ('A', 0)]
    assert not any(t == 'A' for t, x in a[:2])
    assert sum(x <= y for t, x in a if t == 'A' for u, y in a if u == 'B') == 4
    assert sum(t == 'A' for t, x in sorted(a, key=lambda z:(z[1], z[0]))[:2]) == 2
    # Inclusion of a pendant edge 0--1 on all labelled subcubic five-vertex hosts.
    choices = list(combinations(range(1, 5), 2))
    def matching(edges):
        for k in (2, 1):
            if any(len(set(sum(f, ()))) == 2*k for f in combinations(edges, k)):
                return k
        return 0
    hosts = 0
    for mask in range(1 << len(choices)):
        host = [e for j, e in enumerate(choices) if mask >> j & 1]
        if sum(1 in e for e in host) > 2:
            continue
        hosts += 1
        b = F(2, 3)
        marginal = 0
        for k in range(len(host)+1):
            for live in combinations(host, k):
                gain = matching(live+((0, 1),))-matching(live)
                if not any(1 in e for e in live):
                    assert gain == 1
                marginal += gain*b**k*(1-b)**(len(host)-k)
        assert (1-b)**2 <= marginal <= 1
    return f'108/225   Split ties, pendant lower bound on {hosts} subcubic hosts'


def check_row_codes():
    for n in range(3, 8):
        # Independent letters 0,...,n-2, final column their sum.
        data = defaultdict(int)
        decoded = defaultdict(int)
        for p in permutations(range(n)):
            s = (-1)**sum(p[i] > p[j] for i, j in combinations(range(n), 2))
            for last in range(n-1):
                data[tuple(last if a == n-1 else a for a in p)] += s
            if p[-1] == n-1:
                decoded[p[:-1]] += s
        assert not any(data.values())
        assert len(decoded) == prod(range(1, n)) and all(abs(t) == 1 for t in decoded.values())
    return '47   Determinant cancellation and last-row decoding for n = 3 through 7'


def check_probes():
    # #62, two letters, target dimension 2. Use a finite residue for exact
    # arithmetic of the rational arrays with unit denominators modulo p.
    p, t, d = 1009, 10, 20
    def transpose(a):
        return [list(row) for row in zip(*a)]
    def mul(a, b):
        cols = transpose(b)
        return [[sum(x*y for x, y in zip(row, col)) % p for col in cols] for row in a]
    def add(*terms):
        return [[sum(x) % p for x in zip(*rows)] for rows in zip(*terms)]
    def block(a, b, c):
        return [u+v for u, v in zip(a, b)]+[[0]*d+v for v in c]
    def scale(a, v):
        return [[x*v % p for x in row] for row in a]
    def eye(n):
        return [[int(i == j) for i in range(n)] for j in range(n)]
    def word(mats, w):
        result = eye(len(mats[0]))
        for letter in w:
            result = mul(result, mats[letter])
        return result
    H = [[[(-1)**(i-j+t-1)*pow(i*k**(i-j+t), -1, p) % p if 0 <= j-t < i < t else 0
           for j in range(d)] for i in range(d)] for k in (1, 2)]
    Q = list(map(transpose, H))
    e = [[int(i == t)] for i in range(d)]
    R = mul(e, transpose(e))
    alpha, beta, A = [[2, 1]], [[1], [5]], [[[1, 1], [3, 5]], [[2, 3], [0, 7]]]
    def evaluate(mats):
        return add(*(scale(word(mats, w), mul(mul(alpha, word(A, w)), beta)[0][0])
                     for k in range(4) for w in product(range(2), repeat=k)))
    words = [(), (0,), (1,)]
    u = add(*(mul(mul(word(H, w), e), mul(alpha, word(A, w))) for w in words))
    v = add(*(mul(mul(word(A, w), beta), mul(transpose(e), word(Q, w))) for w in words))
    for mat in [u, transpose(v)]:
        assert any((a*d1-b*c) % p for (a, b), (c, d1) in combinations(mat, 2))
    assert mul(u, beta) == mul(evaluate(H), e)
    assert mul(alpha, v) == mul(transpose(e), evaluate(Q))
    for a in (-1, 0, 1):
        arr = [block(H[i], mul(H[i], R) if a < 0 else scale(R, int(a == i)), Q[i]) for i in (0, 1)]
        f = evaluate(arr)
        upper = [row[d:] for row in f[:d]]
        if a < 0:
            assert add(upper, mul(R, evaluate(Q))) == mul(u, v)
        else:
            assert upper == mul(mul(u, A[a]), v)
    return '31/62   Three order-40 probes, two rank conditions and both endpoint vectors'


def check_scalars():
    for r in range(1, 151):
        a = F(1, 2*r*r)
        assert (1-a)**(r-1)*(1+a*r) >= 1+a/2
    x = F(3, 2)
    assert x**3/3-x**2/2 == 0 and x*(x-1) > 0
    for n in range(1, 151):
        for m in range(2, 100):
            d = (n-1)*m*(m-1)//2+m
            assert d >= n*(m-1)
    return '31/250/261   ABP slack, cubic extrapolation and determinant growth'


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Use Python without -O, so assertions run.')
    for run in (check_interpolation, check_counts, check_automata, check_transvection, check_graphs,
                check_row_codes, check_probes, check_scalars):
        print('PASS', run())

"""Exact verification of the equal-opposite bound 27|K|/m(K) >= 5.46 and the
global multiplier cap max_b = 20239/10000 used in near-equal stability.
Use Python 3.9 or later without -O. The only input is skew.txt.
"""
from fractions import Fraction as Q
from itertools import combinations, product
from math import isqrt
from functools import lru_cache
from pathlib import Path

if not __debug__:
    raise RuntimeError("Keep assertions enabled")
D = Q(123, 50)
MAX_B_CAP = Q(20239, 10000)
I = range(4)
E = tuple(combinations(I, 2))
N = 10**12
obs_max_b = Q(0)

@lru_cache(None)
def lower_cbrt(x):
    a, b = 0, 10*N
    while b - a > 1:
        m = (a + b) // 2
        if Q(m, N)**3 <= x:
            a = m
        else:
            b = m
    assert Q(a, N)**3 <= x < Q(b, N)**3
    return Q(a, N)

def lower_sqrt(x):
    return Q(isqrt(x.numerator * N**2 // x.denominator), N)

@lru_cache(None)
def upper_cost(s, t, l, m):
    if l + m <= 1:
        return Q(0)
    def one(s, t, l, m):
        d = max(s, 1 - t)
        if not d:
            return Q(0)
        a, b = 1 - l, s * m * (1 - t)
        if b <= a * d * d:
            cost = a * d + b / d
        elif b >= a:
            cost = a + b
        else:
            cost = 2 * lower_sqrt(a * b)
        return a * s + m * (1 - t) - cost
    return max(Q(0), one(s, t, l, m), one(t, s, m, l))

def verify(rect, row):
    global obs_max_b
    k = int(row[0])
    b, e, *data = [Q(int(t), 10000) for t in row[1:]]
    if b > obs_max_b:
        obs_max_b = b
    assert b <= MAX_B_CAP
    h, d, l = data[:4], data[4:8], data[8:]
    assert 0 <= k <= 4 and len(data) == 12 and min(d) >= 0 and 0 < b <= 3 and e >= 0
    assert k < 4 or (e == 0 and sum(d) == 0)
    r = [b + d[i] - (2*e + sum(d) if i == k else 0) for i in I]
    assert min(r) > 0 and all(0 < u <= 1 for u in l)
    z = 3 * sum(lower_cbrt(r[i] * l[i]**2) for i in I) - 6*b + (3 - D)*e
    losses = {}
    for i, j in E:
        w = 0 if k in (i, j) else e
        v = h[6 - k - i - j] if k < 4 and k not in (i, j) else 0
        assert abs(v) <= w
        assert l[i] > w - v and l[j] > w + v
        for s, t in product(rect[i], rect[j]):
            losses[i, j, s, t] = upper_cost(s, t, l[i] - w + v, l[j] - w - v)
    for s in product(*rect):
        f = z + sum((r[i] - 2*l[i]) * s[i] for i in I)
        f -= sum(losses[i, j, s[i], s[j]] for i, j in E)
        assert f >= D, (row, s, f)
    return k

def walk(rect, dep=0):
    global splits, plain, weighted, depth
    depth = max(depth, dep)
    a, b = zip(*rect)
    rect = [(max(a[:i+1]), min(b[i:])) for i in I]
    assert all(x <= y for x, y in rect)
    row = next(lines).split()
    if row[0] == 's':
        splits += 1
        j = int(row[1])
        assert j in I
        x, y = rect[j]
        assert x < y
        mid = (x + y) / 2
        for bounds in [(x, mid), (mid, y)]:
            child = rect.copy()
            child[j] = bounds
            walk(child, dep + 1)
    elif verify(rect, row) == 4:
        plain += 1
    else:
        assert int(row[0]) == 3
        for k in range(3):
            assert verify(rect, next(lines).split()) == k
        weighted += 1

if __name__ == '__main__':
    splits = plain = weighted = depth = 0
    lines = iter(Path(__file__).with_name('skew.txt').read_text().splitlines())
    walk([(Q(0), Q(1))]*4)
    assert not list(lines)
    assert splits + 1 == plain + weighted
    assert obs_max_b == MAX_B_CAP
    print(f"PASS skew: D = {D} (3+D = {3+D}), Splits {splits}, Plain {plain}, Four-case {weighted}, Depth {depth}, max_b = {obs_max_b}")

"""Finite certificates for Balanced rectangular grids for exact tensor contraction.

Run python -B verify.py with assertions enabled. The inequalities use
rational arithmetic. Decimal output is for convenient reading only.
"""
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import isqrt
from random import Random

if not __debug__:
    raise RuntimeError("Run without -O so the checks are active.")

EDGES = tuple(combinations(range(9), 2))
PLANS = ("012345678", "036147258", "057138246", "048237156")
POINTS = frozenset(range(9))


def vectors(order, fast):
    """Return pairs (is_internal, support) for all operations."""
    triples = [tuple(map(int, order[j:j + 3])) for j in (0, 3, 6)]
    parts = [triples]
    for a, b, c in triples:
        parts.append(((b,), (c,), POINTS - {b, c}))
        parts.append(((a,), (b, c), POINTS - {a, b, c}))
    coeffs = {(1, 1, 1)}
    if fast:
        coeffs = set(permutations((4, 3, 2))) | set(permutations((4, 4, 0)))
    for i, partition in enumerate(parts):
        labels = {x: j for j, part in enumerate(partition) for x in part}
        assert labels.keys() == POINTS
        for c in sorted(coeffs):
            yield i != 0, tuple(0 if labels[a] == labels[b] else
                                c[3 - labels[a] - labels[b]] for a, b in EDGES)


def pair_bounds():
    for fast in (False, True):
        plans = [list(vectors(p, fast)) for p in PLANS]
        mx = exc = count = 0
        for first, second in combinations(plans, 2):
            for (i, p), (j, q) in product(first, second):
                score = sum(a*a + b*b + 6*a*b for a, b in zip(p, q))
                count += 1
                mx = max(mx, score)
                if i or j:
                    exc = max(exc, score)
        assert count == 6*(63 if fast else 7)**2
        assert mx == (1494 if fast else 162)
        if fast:
            assert exc <= 1413
            assert mx + exc < 54**2
        print("pair count, maximum, intermediate maximum:", count, mx, exc)
    assert F(6*162, 3*16) == F(9, 2)**2


def moments():
    """All 1,680 labeled partitions, signed on AB and AC."""
    cov = [[0]*36 for _ in EDGES]
    totals = [0]*36
    count = 0
    for a in combinations(POINTS, 3):
        for b in combinations(POINTS - set(a), 3):
            labels = {x: 0 if x in a else 1 if x in b else 2 for x in POINTS}
            c = []
            for j, (x, y) in enumerate(EDGES):
                u, v = sorted((labels[x], labels[y]))
                totals[j] += u != v
                c.append((0, 1, -1)[v] if u == 0 else 0)
            assert sum(c) == 0 and c.count(1) == c.count(-1) == 9
            for row, x in zip(cov, c):
                if x:
                    for j, y in enumerate(c):
                        row[j] += x*y
            count += 1
    assert count == 1680 and set(totals) == {count*3//4}
    vals = (-F(1, 21), F(1, 28), F(1, 2))
    for e, row in zip(EDGES, cov):
        for f, v in zip(EDGES, row):
            assert F(v, count) == vals[len(set(e) & set(f))]
    eigen = vals[2] - vals[0] + 5*(vals[1] - vals[0])
    assert eigen == F(27, 28)
    assert F(9, 16)*F(27, 4) + F(21, 10)*3*eigen < F(729, 64)
    assert F(9, 16)*F(81, 4) == F(27, 8)**2
    print("signed second moment matrix:", count, "partitions, eigenvalue", eigen)


def shape_prices():
    """Check the curved price envelope with integer cross-multiplication."""
    count = 0
    for x in range(1, 81):
        for y in range(x + 1):
            for z in range(y + 1):
                t = x + y + z
                d = (x-y)**2 + (y-z)**2 + (z-x)**2
                cap80 = 45*t*t + 168*d  # 80 times the quadratic allowance
                linear4 = max(4*(x+y), 4*x + 3*y + 2*z)
                assert 80*(x+y)**2 <= cap80
                if 8*(x-z) >= t:
                    assert 5*linear4**2 <= cap80
                else:
                    assert z*(x+y) > x*y and 4*z > t
                    xyz = x*y*z
                    numerator = 2*t*xyz + (x*y)**2 + (x*z)**2 + (y*z)**2
                    assert 5*min(linear4*xyz, numerator)**2 <= cap80*xyz**2
                count += 1
    assert count == 91880
    print("nonzero integer shapes through 80:", count)


def up(z):
    """Upper enclosure of sqrt(z) with absolute error at most 10^-24."""
    z = F(z)
    unit = 10**24
    t = isqrt(z.numerator*unit*unit // z.denominator)
    return F(t + 1, unit)


def log_upper(n):
    return F((n**65536 - 1).bit_length(), 65536)


def beta(g):
    return up(F(4*g + 10, 9*g))


def costs(g, stream):
    lcap = 4 + F(14, g*g)
    y = 2 + F(g - 1, g*g)*lcap
    term = (beta(g) if stream else 1)*up(F(g-1, 2*g)*y)/g
    priv = up(lcap*F(g*g - 1, 2*g*g))/(g*g)
    emit = up(4*F(g-1, g)*y)/g
    return term + priv, emit


def constants():
    contributions = [up(8)*beta(16)*up(F(15, 16))]
    for i in range(3):
        h, _ = costs(16**(2**i), True)
        contributions.append(up(8*2**(i+1))*h)
    contributions.append(up(8)*16/2**32)
    caps = list(map(F, ("1.96320317", ".20574573", ".01495366",
                        ".00008139", ".00000002")))
    assert all(a < b for a, b in zip(contributions, caps))
    assert sum(caps) < F("2.184")
    h, e = costs(9, False)
    assert up(2)*h < F(".18777") and e < F(".32540")
    assert up(2)*h + e < F(".514")
    assert up(2)*(2*up(2) + 4)/81 < F(".120")
    assert F(".514")**2 < F(9, 32)
    plain = up(log_upper(9))
    fast = plain*F(3, 4)*F(1000001, 1000000)
    assert plain < F("1.781") and fast < F("1.33533")
    print("streamed upper enclosure including tail:", float(sum(contributions)))
    print("ordinary and fast upper enclosures:", float(plain), float(fast))
    print("last table build in units of s/sqrt(N):", float(up(2)*h + e))


def placement_and_chunks():
    random = Random(360)
    for a in range(2, 18):
        for b in range(a, 5*a, a):
            cells = [(j % a, (j + j//b) % b) for j in range(a*b)]
            assert len(set(cells)) == a*b
            w = sorted((random.randrange(10000) for _ in cells), reverse=True)
            for axis, count in enumerate([a, b]):
                loads = [0]*count
                for j, cell in enumerate(cells):
                    loads[cell[axis]] += w[j]
                    assert (j+1)//count <= sum(p[axis] == cell[axis]
                        for p in cells[:j+1]) <= (j+count)//count
                assert count*max(loads) <= sum(w) + (count-1)*max(w)
    for bound in range(1, 12):
        for x, y in product(range(46), repeat=2):
            n = max(1, (max(x, y) + bound - 1)//bound)
            widths = [[(w+n-1-j)//n for j in range(n)] for w in (x, y)]
            for w, parts in zip((x, y), widths):
                assert sum(parts) == w and max(parts) <= bound
                assert abs(sum(parts[::2]) - sum(parts[1::2])) <= bound
            sent = sum(widths[0][::2]) + sum(widths[1][1::2])
            assert abs(2*sent - x - y) <= 2*bound
    print("rectangular placements and alternating chunks: OK")


def tiny_grid():
    """Check the two global directions on the same signed six-site clique.

    At each crossing use a four-dimensional integral change of basis
    I+e_01 and its inverse. This checks summation and index conventions,
    not the asymptotically efficient crossing construction.
    """
    rng = Random(61)
    sites = tuple(range(6))
    edges = tuple(combinations(sites, 2))
    data = [[rng.randrange(-3, 4) for _ in range(32)] for _ in sites]

    def entry(i, ends):
        return data[i][sum(ends[i, j] << (j if j < i else j-1)
                           for j in sites if j != i)]

    direct = 0
    for bits in product(range(2), repeat=15):
        ends = {}
        for (i, j), value in zip(edges, bits):
            ends[i, j] = ends[j, i] = value
        term = 1
        for i in sites:
            term *= entry(i, ends)
        direct += term

    def contract(rows):
        a, b = len(rows), len(rows[0])
        pairs = tuple(combinations(range(a), 2))
        local = tuple(combinations(range(b), 2))
        # Each pair of rows has b straight bits and one rank-4 index
        # for every pair of columns. Precompute one table per row.
        bundle = list(product(*([range(2)]*b + [range(4)]*len(local))))
        tables = []
        for i, row in enumerate(rows):
            tab = {}
            for key in product(range(len(bundle)), repeat=a-1):
                outside = {}
                todo = []
                for j, idx in zip((j for j in range(a) if j != i), key):
                    q = bundle[idx]
                    for u in range(b):
                        outside[row[u], rows[j][u]] = q[u]
                    for (u, v), rank in zip(local, q[b:]):
                        # Reverse the two endpoint labels on the second
                        # row so the local pairs represent the diagonals.
                        if i > j:
                            u, v = v, u
                        options = [(rank, 1)]
                        if i < j and rank == 1:
                            options.append((0, 1))
                        if i > j and rank == 0:
                            options.append((1, -1))
                        todo.append(((row[u], rows[j][v]), (row[v], rows[j][u]), options))
                total = 0
                for choices in product(*(e[2] for e in todo)):
                    sign = 1
                    for (first, second, _), (label, weight) in zip(todo, choices):
                        outside[first], outside[second] = divmod(label, 2)
                        sign *= weight
                    for inner in product(range(2), repeat=len(local)):
                        for (u, v), bit in zip(local, inner):
                            outside[row[u], row[v]] = outside[row[v], row[u]] = bit
                        term = sign
                        for vertex in row:
                            term *= entry(vertex, outside)
                        total += term
                tab[key] = total
            tables.append(tab)
        total = 0
        for labels in product(range(len(bundle)), repeat=len(pairs)):
            term = 1
            for i, table in enumerate(tables):
                term *= table[tuple(x for pair, x in zip(pairs, labels) if i in pair)]
            total += term
        return total

    rows = ((0, 1, 2), (3, 4, 5))
    assert direct == contract(rows) == contract(tuple(zip(*rows)))
    print("signed 2 by 3 grid, direct and both directions:", direct)


if __name__ == "__main__":
    pair_bounds()
    moments()
    shape_prices()
    constants()
    placement_and_chunks()
    tiny_grid()
    print("All finite checks passed.")

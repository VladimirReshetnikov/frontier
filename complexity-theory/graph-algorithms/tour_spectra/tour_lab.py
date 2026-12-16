"""Small exact models of the tour spectrum reductions. Only Python 3.10+ is needed.

Vertices are 0,...,n-1. Graphs are dictionaries {(tail, head): integer cost}.
The contraction is evaluated exhaustively. This file does not implement either
of the fast tensor algorithms invoked in the paper.
"""
from collections import Counter, defaultdict
from itertools import combinations, permutations, product
from math import comb, prod


def one_cycle(mapping):
    start = next(iter(mapping))
    u = start
    for i in range(1, len(mapping) + 1):
        u = mapping[u]
        if u == start:
            return i == len(mapping)
    return False


def tours(n, graph):
    """Anchor the cyclic order at 0, independent of the matching code."""
    for rest in permutations(range(1, n)):
        p = (0,) + rest + (0,)
        edges = tuple(sorted(zip(p, p[1:])))
        if all(e in graph for e in edges):
            yield edges, sum(graph[e] for e in edges)


def firsts(n, graph, q):
    ans = {}
    for t, cost in tours(n, graph):
        ans[cost % q] = min(t, ans.get(cost % q, t))
    return ans


def cut_column(edges, Y):
    """Cut coordinates (side of each tail, side of each head), tail 0 fixed.
    Here tail 0 means the first tail in the sorted *partial* matching."""
    k = len(edges)
    pos = {v: i for i, v in enumerate(Y)}
    col = 0
    for a in range(1 << (k-1)):
        h = sum((((a << 1) >> i) & 1) << pos[v]
                for i, (_, v) in enumerate(edges))
        col |= 1 << ((a << k) | h)
    return col


def greedy(candidates, Y):
    pivots, kept = {}, []
    for edges in sorted(set(candidates)):
        col = cut_column(edges, Y)
        while col:
            i = col.bit_length() - 1
            if i not in pivots:
                pivots[i] = col
                kept.append(edges)
                break
            col ^= pivots[i]
    return kept


def basis_family(X, Y, graph, q):
    """Residue-indexed representative DP, separately for one endpoint pair."""
    prev = {((), 0): [()]}
    for x in X:
        cand = defaultdict(list)
        for (heads, a), paths in prev.items():
            for y in Y:
                if y not in heads and (x, y) in graph:
                    key = tuple(sorted(heads+(y,))), (a+graph[x, y]) % q
                    cand[key].extend(P+((x, y),) for P in paths)
        prev = {key: greedy(val, key[0]) for key, val in cand.items()}
    return {path for val in prev.values() for path in val}


def routing_family(X, Y, graph, q, weighted=False):
    """Exhaustive first completing connectors. For tests we retain them in a set."""
    matchings = []
    for p in permutations(Y):
        M = tuple(zip(X, p))
        if all(e in graph for e in M):
            matchings.append((M, sum(graph[e] for e in M)))
    result = set()
    for route in permutations(X):
        rho = dict(zip(Y, route))
        best = {}
        for M, cost in matchings:
            if one_cycle({x: rho[y] for x, y in M}):
                a = cost % q
                key = (cost if weighted else 0, M)
                best[a] = min(best.get(a, key), key)
        result.update(key[1] for key in best.values())
    return result


def pieces(n, graph, r, q, basis=True, weighted=False):
    assert not weighted or not basis
    subsets = list(combinations(range(n), r))
    F = set()
    for X, Y in product(subsets, repeat=2):
        if basis:
            F.update(basis_family(X, Y, graph, q))
        else:
            F.update(routing_family(X, Y, graph, q, weighted))
    return sorted(F)


def hosts(F, r, d=None):
    """Use the tightest integer threshold certified by |F| for visibility."""
    if not F:
        return []
    if d is None:
        d = 1
        while d**r < len(F):
            d += 1
    assert d**r >= len(F)
    frequency, size = defaultdict(Counter), Counter()
    for M in F:
        for j in range(r):
            for z in combinations(M, j):
                frequency[z].update(M)
                size[z] += 1
    return sorted({tuple(sorted(e for e, k in c.items() if d*k >= size[z]))
                   for z, c in frequency.items()})


def modular_model(n, graph, q, r):
    """Evaluate the union on small instances by exhaustive sparse-tour counting."""
    answer = {}
    F = pieces(n, graph, r, q)
    for H in hosts(F, r):
        for t, v in tours(n, {e: graph[e] for e in H}):
            a = v % q
            answer[a] = min(t, answer.get(a, t))
    return answer


def primes():
    x = 2
    while True:
        j = 2
        while j*j <= x and x % j:
            j += 1
        if j*j > x:
            yield x
        x += 1


def recover(n, graph, oracle):
    """Run the doubling certificate. An oracle returns one tour per residue."""
    B = max(1, (2*n*max(map(abs, graph.values()), default=0)).bit_length())
    t = 1
    while True:
        pgen = primes()
        best, pstar = -1, None
        for _ in range(B*comb(t+1, 2)+1):
            p = next(pgen)
            count = len(oracle(p))
            if count > t:
                break
            if count > best:
                best, pstar = count, p
        else:
            return {sum(graph[e] for e in tour): tour
                    for tour in oracle(pstar).values()}, pstar, t
        t *= 2


def parity(values):
    return sum(x > y for i, x in enumerate(values)
               for y in values[i+1:]) % 2


def unrank(m, k, rank):
    """Lexicographic unranking of a k-subset. None denotes an invalid code."""
    if not 0 <= rank < comb(m, k):
        return None
    out = []
    for i in range(m):
        if k == 0:
            break
        include = comb(m-i-1, k-1)
        if rank < include:
            out.append(i)
            k -= 1
        else:
            rank -= include
    return tuple(out)


def cell_choices(arcs, cap):
    """Enumerate the profile and all valid bit strings for this cell.
    Strings out of range and double marks on one arc give zero, so skip them."""
    marked = [(u, v, col) for u, v in arcs for col in (0, 1)]
    for h in range(min(len(arcs), cap)+1):
        for rank in range(comb(len(marked), h)):
            picked = [marked[i] for i in unrank(len(marked), h, rank)]
            if len({x for x, y, a in picked}) < h:
                continue
            if len({y for x, y, a in picked}) < h:
                continue
            yield picked


def signed_terms(n, graph, blocks):
    """Generate nonzero terms of the blocked network with signs and local costs.
    Join the cell lists exactly (the equality wires are implicit)."""
    g = len(blocks)
    owner = {v: i for i, B in enumerate(blocks) for v in B}
    cells = defaultdict(list)
    for e in sorted(graph):
        cells[owner[e[0]], owner[e[1]]].append(e)
    pairs = sorted(cells)
    used_x, used_y, entries = set(), set(), {}

    def visit(j):
        if j < len(pairs):
            i, k = key = pairs[j]
            cap = min(len(blocks[i]), len(blocks[k]), n-len(used_x))
            for pick in cell_choices(cells[key], cap):
                xs, ys = {a[0] for a in pick}, {a[1] for a in pick}
                if used_x & xs or used_y & ys:
                    continue
                used_x.update(xs)
                used_y.update(ys)
                entries[key] = pick
                yield from visit(j+1)
                used_x.difference_update(xs)
                used_y.difference_update(ys)
            return
        if len(used_x) != n:
            return
        h = {key: sum(c for x, y, c in A) for key, A in entries.items()}
        signbit = sum(h.values()) + sum(
            h[i,k]*h[a,b] for i,k in pairs for a,b in pairs if i < a and k > b)
        costs = []
        for i in range(g):
            out = [e for a,b in pairs if a == i for e in entries[a,b]]
            inc = [e for a,b in pairs if b == i for e in entries[a,b]]
            colors = {x:c for x,y,c in out}
            if colors != {y:c for x,y,c in inc} or colors.get(0, 0):
                return
            signbit += parity([x for x,y,c in out if c])
            signbit += parity([y for x,y,c in inc if c])
            costs.append(sum(graph[x,y] for x,y,c in out))
        yield (-1)**(signbit % 2), tuple(costs)
    yield from visit(0)


def polynomial_remainder(a, b):
    while a.bit_length() >= b.bit_length():
        a ^= b << (a.bit_length()-b.bit_length())
    return a


def irreducible(d):
    for f in range((1 << d)+1, 2 << d, 2):
        if all(polynomial_remainder(f, t)
               for t in range(2, 1 << (d//2 + 1))):
            return f
    raise AssertionError('no irreducible')


class Ring:
    """(Z/2^P)[U]/f, with f monic irreducible modulo two."""
    def __init__(self, d, P):
        self.d, self.P, self.m = d, P, 1 << P
        f = irreducible(d)
        self.f = [i for i in range(d) if (f >> i) & 1]
        self.one = (1,) + (0,)*(d-1)
        self.N = (1 << d)-1
        self.U = self.reduce([0, 1]+[0]*(d-1))

    def reduce(self, a):
        d = self.d
        for j in range(len(a)-1, d-1, -1):
            for i in self.f:
                a[j-d+i] -= a[j]
        return tuple(x % self.m for x in a[:d])

    def mul(self, a, b):
        c = [0]*(2*self.d-1)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                c[i+j] += x*y
        return self.reduce(c)

    def power(self, a, k):
        b = self.one
        while k:
            if k & 1:
                b = self.mul(a, b)
            a = self.mul(a, a)
            k >>= 1
        return b

    def roots(self):
        for x in range(1, self.N+1):
            a = tuple((x >> i) & 1 for i in range(self.d))
            for _ in range(self.P):
                a = self.power(a, self.N+1)
            assert self.power(a, self.N) == self.one
            yield a

    def scalar_hub(self, factors):
        """Constant coordinate of the product by scalar contraction."""
        hub = [self.power(self.U, i)[0]
               for i in range(len(factors)*(self.d-1)+1)]
        return sum(hub[sum(alpha)]*prod(a[i] for a, i in zip(factors, alpha))
                   for alpha in product(range(self.d), repeat=len(factors))) % self.m


def recover_coefficients(terms, degree, precision):
    """Use the extension and the scalar hub for the entire inverse transform."""
    d = (degree+1).bit_length()
    R = Ring(d, precision)
    ans = [0]*(degree+1)
    for w in R.roots():
        # Scalarize the product once per local assignment, then sum coordinates.
        value = [0]*d
        for sign, costs in terms:
            factors = [R.power(w, c) for c in costs]
            for alpha in product(range(d), repeat=len(costs)):
                scale = sign*prod(a[i] for a, i in zip(factors, alpha))
                for j, x in enumerate(R.power(R.U, sum(alpha))):
                    value[j] += scale*x
        for k in range(degree+1):
            ans[k] += R.mul(value, R.power(w, (-k) % R.N))[0]
    return [(a*pow(R.N, -1, R.m)) % R.m for a in ans]


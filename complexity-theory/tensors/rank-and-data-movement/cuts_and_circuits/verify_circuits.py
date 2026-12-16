#!/usr/bin/env python3
"""Finite checks for min-cut contraction and change of variables.

Run with Python 3.9+ and no third-party packages.  The circuit equalities
below are compared coefficient by coefficient.  The loops do not evaluate
or certify the asymptotic matrix multiplication exponent.
"""
from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement, product

# Each index ranges over q symbols.  All six edges have capacity one.
V = frozenset(range(5))
E = tuple(map(frozenset, [(0, 1), (3, 4), (0, 2, 4),
                           (0, 1, 3), (1, 2), (2, 3, 4)]))
INC = {v: tuple(e for e, edge in enumerate(E) if v in edge) for v in V}


def require(condition, detail):
    if not condition:
        raise AssertionError(detail)


def boundary(S):
    return tuple(e for e, edge in enumerate(E) if edge & S and edge - S)


def interior(S):
    return tuple(e for e, edge in enumerate(E) if edge <= S)


def restrictions(z, indices):
    return tuple(z[i] for i in indices)


def check_tree():
    """The proposed cut tree is the path 0--1--2--3--4."""
    cuts = {frozenset(i for i in range(4) if mask >> i & 1)
            for mask in range(1, 16)}
    weights = [len(boundary(frozenset(range(i + 1)))) for i in range(4)]
    for s, t in combinations(sorted(V), 2):
        direct = min(len(boundary(S)) for S in cuts if (s in S) != (t in S))
        require(min(weights[s:t]) == direct, ("cut", s, t))
    require(weights == [3] * 4, "unexpected cut weights")
    print("Cut tree passed: 15 unordered cuts, 10 pairs, 4 fundamental cuts.")


# Keys are (shore, root).  For each crossing index the indicated route
# starts at an incident vertex in the shore and ends at the root.  Each
# route consists of triples (left vertex, internal edge ID, right vertex).
# The zero-length route is direct.  For example the 2,3,4 shore sends
# crossing index 3 to root 2 via hyperedge 5 = {2,3,4}.  Vertex 4 ignores
# that signal when it is not a route endpoint.
def branch(i, step):
    return frozenset(range(i, -1 if step < 0 else 5, step)), i


ROUTES = {
    branch(0, -1): {},
    branch(1, -1): {2: [(0, 0, 1)]},
    branch(2, -1): {3: [(1, 4, 2)]},
    branch(3, -1): {2: [(0, 3, 3)]},
    branch(4, 1): {},
    branch(3, 1): {2: [(4, 1, 3)]},
    branch(2, 1): {3: [(3, 5, 2)]},
    branch(1, 1): {2: [(2, 4, 1)]},
}


def wiring(key):
    """Build local copy/zero tests and the surviving root variable."""
    S, root = key
    routes = ROUTES[key]
    internal = set(interior(S))
    eq = {v: [] for v in S}
    used = set()
    root_ports = []
    require(set(routes) <= set(boundary(S)), "mislabelled crossing")
    for port in boundary(S):
        current = port
        pos = routes[port][0][0] if port in routes else root
        require(pos in E[port] & S, "invalid entry")
        for u, e, v in routes.get(port, []):
            require(pos == u and u in E[e] and v in E[e], "broken route")
            require(e in internal and e not in used, "capacity exceeded")
            used.add(e)
            eq[u].append((current, e))
            pos, current = v, e
        require(pos == root, "unrouted port")
        root_ports.append(current)
    # Pin each unused internal index at a single incident vertex.
    pins = {v: [] for v in S}
    for e in internal - used:
        pins[min(E[e])].append(e)
    for v in S:
        tested = set(pins[v]) | {i for pair in eq[v] for i in pair}
        if v == root:
            tested.update(root_ports)
        require(tested <= set(INC[v]), "nonlocal test")

    def specialize(z):
        for v in S:
            if any(z[i] for i in pins[v]) or any(z[i] != z[j] for i, j in eq[v]):
                return None
        return restrictions(z, root_ports)

    return specialize


def check_quotients(q):
    """Specialize all branches at once, compare with the star quotient."""
    for center in sorted(V):
        keys = [branch(center + step, step) for step in (-1, 1)
                if center + step in V]
        maps = [wiring(key) for key in keys]
        obtained = Counter()
        for z in product(range(q), repeat=len(E)):
            survivors = tuple(f(z) for f in maps)
            if None not in survivors:
                obtained[(restrictions(z, INC[center]),) + survivors] += 1
        ports = [INC[center]] + [boundary(S) for S, root in keys]
        remaining = sorted(set().union(*ports))
        expected = Counter()
        for w in product(range(q), repeat=len(remaining)):
            z = dict(zip(remaining, w))
            expected[tuple(restrictions(z, p) for p in ports)] += 1
        require(obtained == expected, ("simultaneous contraction", center, q))
    print("Alphabet %d: all 5 star quotients passed, with 8 directed branches." % q)


def shore_messages(S, q):
    """Coefficients of derivatives at the complementary dummy vertex."""
    result = defaultdict(list)
    ports = boundary(S)
    indices = ports + interior(S)
    for values in product(range(q), repeat=len(indices)):
        z = dict(zip(indices, values))
        monomial = tuple((v, restrictions(z, INC[v])) for v in sorted(S))
        result[restrictions(z, ports)].append(monomial)
    return result


def check_gluing(q):
    direct = Counter(tuple((v, restrictions(z, INC[v])) for v in sorted(V))
                     for z in product(range(q), repeat=len(E)))
    for i in range(4):
        S = frozenset(range(i + 1))
        left, right = shore_messages(S, q), shore_messages(V - S, q)
        glued = Counter(tuple(sorted(a + b)) for port in left
                        for a in left[port] for b in right[port])
        require(glued == direct, ("gradient gluing", i, q))
    print("Alphabet %d: all 4 message products match %d original monomials."
          % (q, len(direct)))


def check_change(k):
    """Polynomial pullback by M, degree k on 2k variables.

    A key records one input coefficient, a commutative monomial in the
    matrix entries, and one output monomial.  We first work over Z, then
    reduce modulo small primes, including primes dividing k!.
    """
    n = 2 * k
    basis = list(combinations_with_replacement(range(n), k))
    expansion, lifted = Counter(), Counter()
    for a in basis:
        # Expand the product of k linear forms by distributivity.
        terms = Counter({((), ()): 1})
        for row in a:
            new = Counter()
            for (m, b), coeff in terms.items():
                for col in range(n):
                    key = (tuple(sorted(m + ((row, col),))),
                           tuple(sorted(b + (col,))))
                    new[key] += coeff
            terms = new
        for (m, b), coeff in terms.items():
            expansion[a, m, b] += coeff
        # Lift to a single ordered word. Apply one matrix on each axis
        # and then sum the words that project to the same monomial.
        for out in product(range(n), repeat=k):
            lifted[a, tuple(sorted(zip(a, out))), tuple(sorted(out))] += 1
    require(expansion == lifted, ("ordered lift", k))

    # Restrict f to one coordinate per block, M = diag(B,I,...,I).
    # The result must be a product of size (2**(k-1), 2) by (2, 2).
    restricted = Counter()
    for (a, m, b), coeff in expansion.items():
        if tuple(i // 2 for i in a) != tuple(range(k)):
            continue
        if any((i >= 2 or j >= 2) and i != j for i, j in m):
            continue
        restricted[a, tuple((i, j) for i, j in m if i < 2), b] += coeff
    matrix = Counter()
    for tail in product(*(range(2 * i, 2 * i + 2) for i in range(1, k))):
        for i, j in product(range(2), repeat=2):
            matrix[(i,) + tail, ((i, j),), (j,) + tail] += 1
    require(restricted == matrix, ("matrix slice", k))
    for p in (2, 3, 5):
        def mod(poly):
            return {key: c % p for key, c in poly.items() if c % p}
        require(mod(lifted) == mod(expansion), ("lift", k, p))
        require(mod(restricted) == mod(matrix), ("slice", k, p))
    print("Degree %d: %d pullback terms and %d slice terms agree over Z and F2,F3,F5."
          % (k, len(expansion), len(matrix)))


if __name__ == "__main__":
    check_tree()
    for alphabet in (2, 3):
        check_quotients(alphabet)
        check_gluing(alphabet)
    for degree in (2, 3):
        check_change(degree)

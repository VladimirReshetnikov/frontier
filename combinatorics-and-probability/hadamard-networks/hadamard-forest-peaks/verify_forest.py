"""Finite checks for the forest contraction theorem. Python 3.9+, standard library."""
from cmath import exp
from collections import Counter
from itertools import combinations, permutations, product
from math import gcd, pi


def induced_forest(n, edges, deleted):
    """Return neighbor sets and component count, or None when a cycle occurs."""
    neighbors = {i: set() for i in range(n) if not (deleted >> i & 1)}
    roots = list(range(n))

    def root(i):
        while roots[i] != i:
            i = roots[i]
        return i

    components = len(neighbors)
    for i, j in edges:
        if i not in neighbors or j not in neighbors:
            continue
        a, b = root(i), root(j)
        if a == b:
            return None
        roots[a] = b
        components -= 1
        neighbors[i].add(j)
        neighbors[j].add(i)
    return neighbors, components


def min_forcing(neighbors):
    vertices = set(neighbors)
    for size in range(len(vertices) + 1):
        for start in combinations(sorted(vertices), size):
            colored = set(start)
            while colored != vertices:
                forced = set()
                for v in colored:
                    remaining = neighbors[v] - colored
                    if len(remaining) == 1:
                        forced.update(remaining)
                if not forced:
                    break
                colored.update(forced)
            if colored == vertices:
                return size


def best_separator(n, edges):
    best = (-1, 0)
    for mask in range(1 << n):
        adj, count = induced_forest(n, edges, mask)
        if all(len(row) <= 2 for row in adj.values()):
            best = max(best, (count - bin(mask).count('1'), mask))
    return best


def check_forests():
    counts = []
    for n in range(1, 7):
        count = 0
        possible = list(combinations(range(n), 2))
        for size in range(n):
            for edges in combinations(possible, size):
                forest = induced_forest(n, edges, 0)
                if forest is None:
                    continue
                count += 1
                # Keeping a degree-at-most-two subforest gives a path partition.
                path_number = min(n - len(kept) for k in range(size + 1)
                                  for kept in combinations(edges, k)
                                  if all(len(row) <= 2 for row in
                                         induced_forest(n, kept, 0)[0].values()))
                assert path_number == min_forcing(forest[0])
                assert path_number == best_separator(n, edges)[0]
        counts.append(count)
    print("All labelled forests, n=1,...,6:", counts, "(total", sum(counts), ")")


# Low-to-high coefficients for Phi_(2q).
CYCLOTOMIC = {2: (1, 0, 1), 3: (1, -1, 1), 4: (1, 0, 0, 0, 1),
              6: (1, 0, -1, 0, 1)}


def abs_square(hist, q):
    """Exact square of |sum_j hist[j]*exp(pi*i*j/q)| as a reduced polynomial."""
    m = 2 * q
    coeffs = [sum(hist[j] * hist[(j-k) % m] for j in range(m)) for k in range(m)]
    poly = CYCLOTOMIC[q]
    while len(coeffs) >= len(poly):
        high = coeffs[-1]
        offset = len(coeffs) - len(poly)
        for j, p in enumerate(poly):
            coeffs[j + offset] -= high * p
        coeffs.pop()
    return tuple(coeffs)


def check_plateau(name, n, edges, moduli):
    paths, mask = best_separator(n, edges)
    adj, _ = induced_forest(n, edges, mask)
    diag = [-len(adj.get(i, ())) for i in range(n)]
    for q in moduli:
        points = list(product(range(q), repeat=n))
        exponents = [2 * sum(x[i]*x[j] for i, j in edges)
                     + sum(d*z*(z-q) for d, z in zip(diag, x)) for x in points]
        peak = q**(n + paths)
        nonzero = 0
        for twist in points:
            hist = [0] * (2*q)
            for x, exponent in zip(points, exponents):
                linear = sum(a*b for a, b in zip(x, twist))
                hist[(exponent + 2*linear) % (2*q)] += 1
            constant, *tail = abs_square(hist, q)
            assert not any(tail) and constant in (0, peak)
            nonzero += (constant == peak)
        assert nonzero == q**(n-paths)
        print(f"{name:13s} q={q}: nonzero twists {nonzero}/{q**n}, squared peak {peak}")


def hadamard4(k):
    """A fixed list of independently deformed order-four Hadamards."""
    a = exp(2j*pi*k/31)
    return [[1, 1, 1, 1], [1, a, -1, -a], [1, -1, 1, -1], [1, -a, -1, a]]


def check_branch():
    # Two adjacent centers and four arms of length two: n=10, P=2.
    # The same flat vector maps to twice itself on any outer arm edge.
    x = (1, 1, -1, 1)
    center_edge = hadamard4(1)
    targets = (1, 3)
    profiles = []
    for arm in range(4):
        first, last = hadamard4(2 + 2*arm), hadamard4(3 + 2*arm)
        target = targets[arm//2]
        hx = [sum(last[u][v]*x[v] for v in range(4)) for u in range(4)]
        assert max(abs(hx[u]-2*x[u]) for u in range(4)) < 1e-12
        phases = [(first[target][u]*hx[u]/2).conjugate() for u in range(4)]
        profiles.append([sum(first[i][u]*phases[u]*hx[u] for u in range(4))
                         for i in range(4)])
    pin = 4**6
    for i, j in product(range(4), repeat=2):
        amplitude = (center_edge[i][j] * profiles[0][i] * profiles[1][i]
                     * profiles[2][j] * profiles[3][j])
        expected = pin*center_edge[i][j] if (i, j) == targets else 0
        assert abs(amplitude - expected) < 1e-9
    print("Nine deformed H4 edges: target (1,3) has modulus 4096; 15 others vanish (tol 1e-9).")


def shift_collisions(sigma):
    """Count pairs sharing the same first difference for each shift."""
    q = len(sigma)
    counts = []
    for h in range(q):
        fibres = Counter((sigma[(x + h) % q] - sigma[x]) % q for x in range(q))
        counts.append(sum(size * size for size in fibres.values()))
    return counts


def check_triangle():
    counts = shift_collisions((0, 2, 1, 3))
    assert counts == [16, 6, 8, 6]
    print("Four-color swap: shift collision counts", counts, "and energy", sum(counts))
    for q in range(2, 8):
        for sigma in permutations(range(q)):
            a = (sigma[1] - sigma[0]) % q
            affine = gcd(a, q) == 1 and all(
                sigma[x] == (a*x + sigma[0]) % q for x in range(q))
            assert (sum(shift_collisions(sigma)) == q**3) == affine
    print("Maximal energy exactly for affine maps: every permutation for q=2,...,7.")
    for p in (5, 11, 17, 23, 29, 41, 47, 53, 59, 71):
        cube = [pow(x, 3, p) for x in range(p)]
        assert len(set(cube)) == p
        assert shift_collisions(cube) == [p**2] + [2*p-1]*(p-1)
    print("Cubic permutations: exact energy 3*p^2-3*p+1 at ten primes.")


if __name__ == "__main__":
    check_forests()
    check_plateau("path", 3, [(0, 1), (1, 2)], [2, 3, 4, 6])
    check_plateau("star", 4, [(0, 1), (0, 2), (0, 3)], [2, 3, 4, 6])
    check_plateau("double star", 6, [(0, 1), (0, 2), (0, 3), (1, 4), (1, 5)], [2, 3])
    check_plateau("edge+isolates", 4, [(0, 1)], [2, 3, 4])
    check_branch()
    check_triangle()

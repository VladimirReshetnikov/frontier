"""Finite checks of every identity used in the paper.  Run:  python3 -B verify.py
Each block prints one line; any failure raises an AssertionError."""
import random
import sys
from itertools import permutations, product, combinations
from fractions import Fraction as Fr

from pfcore import (all_multigraphs, components, is_pseudoforest, tree_components, phi_direct,
                    psi_direct, tutte_bicircular_bruteforce, tutte_bicircular_from_phi,
                    xminus1_to_xpow)
from models import (EdgeModel, VertexModel, root_system_sum, perm_sign, sign_pieces, inversions,
                    clique_value, peval)
from grouping import balanced_grouping, expected_phi, phi_value, pair_counts
from splitting import split_high_degree

random.seed(20261213)


def families():
    fam = []
    for n in (1, 2, 3, 4):
        fam += [(n, e) for e in all_multigraphs(n, 5, 2)]
    fam += [(5, e) for e in all_multigraphs(5, 5, 1)]
    return fam


def random_graph(n, m):
    pairs = list(combinations(range(n), 2))
    return random.sample(pairs, m)


FAM = families()

# ---- A. Theorem 3.3: root systems with an explicit acyclicity test
count = 0
extra = [(5, e) for e in all_multigraphs(5, 7, 1) if len(e) >= 6]
extra += [(6, random_graph(6, m)) for m in (5, 6, 7, 8) for _ in range(12)]
extra += [(7, random_graph(7, m)) for m in (6, 7, 8) for _ in range(6)]
for n, edges in FAM + extra:
    got = root_system_sum(n, edges)
    want = {tree_components(n, edges): 1} if is_pseudoforest(n, edges) else {}
    assert got == want, (n, edges, got, want)
    count += 1
print("A  root-system identity (Theorem 3.3), graphs checked:", count)

# ---- B. Proposition 5.3: signed edge model equals Phi_G(v, x)
count = 0
for n, edges in FAM:
    assert EdgeModel(n, edges).value() == phi_direct(n, edges), (n, edges)
    count += 1
print("B  signed edge model = Phi_G (Proposition 5.3), graphs checked:", count)

# ---- C. Proposition 5.4: signed vertex model equals Psi_G(z, t)
count = 0
for n, edges in FAM:
    if len(edges) > 4 and n == 5:
        continue
    assert VertexModel(n, edges).value() == psi_direct(n, edges), (n, edges)
    count += 1
print("C  signed vertex model = Psi_G (Proposition 5.4), graphs checked:", count)

# ---- D. rank formula r(A) = n - t(A) and the Tutte polynomial of B(G)
count = 0
for n, edges in FAM:
    if n < 3:
        continue
    a = tutte_bicircular_bruteforce(n, edges)
    b = tutte_bicircular_from_phi(n, edges, xminus1_to_xpow(phi_direct(n, edges)))
    assert a == {k: c for k, c in b.items() if c}, (n, edges)
    count += 1
print("D  Tutte polynomial of B(G) from Phi_G (Lemma 2.1, Corollary 4.1), graphs checked:", count)

# ---- E. Lemma 6.2: sign = (-1)^(X1 + sum of local terms), exhaustively for 5 points
count = 0
for k in range(0, 6):
    for M in combinations(range(5), k):
        for img in permutations(M):
            arcs = dict(zip(M, img))
            sgn = perm_sign({s: t for s, t in arcs.items()})
            for K in (2, 3):
                for group in product(range(K), repeat=5):
                    X1, loc, _ = sign_pieces(arcs, group, K)
                    key = lambda v: (group[v], v)
                    assert (-1) ** inversions(arcs, key) == sgn
                    assert (-1) ** (X1 + sum(loc)) == sgn
                    count += 1
for _ in range(3000):
    n = random.randint(6, 10)
    M = random.sample(range(n), random.randint(0, n))
    img = M[:]
    random.shuffle(img)
    arcs = dict(zip(M, img))
    K = random.randint(2, 5)
    group = [random.randrange(K) for _ in range(n)]
    X1, loc, _ = sign_pieces(arcs, group, K)
    assert (-1) ** (X1 + sum(loc)) == perm_sign(arcs)
    count += 1
print("E  sign factorisation (Lemma 6.2), cases checked:", count)

# ---- F. Lemma 6.3: the signed sums as clique values with a parity register
count = 0
small = [(n, e) for n, e in FAM if 2 <= n <= 4 and 2 <= len(e) <= 4]
random.shuffle(small)
for n, edges in small[:60]:
    for K in (2, 3):
        group = [random.randrange(K) for _ in range(n)]
        em = EdgeModel(n, edges)
        pt = (2, 3)
        assert clique_value(em, group, K, pt) == peval(em.value(), *pt), (n, edges, group)
        vm = VertexModel(n, edges)
        pt = (3, 2)
        assert clique_value(vm, group, K, pt) == peval(vm.value(), *pt), (n, edges, group)
        count += 2
print("F  clique form with parity register (Lemma 6.3), instances checked:", count)

# ---- G. Lemma 6.1: balanced grouping by conditional expectations
count = 0
for n, m, K in ((10, 14, 2), (12, 18, 2), (12, 16, 3), (14, 20, 3)):
    edges = random_graph(n, m)
    deg = [0] * n
    for u, w in edges:
        deg[u] += 1
        deg[w] += 1
    h = balanced_grouping(n, edges, K)
    bound = (2 * max(deg) - 1) * m
    assert expected_phi(n, edges, K, {}) <= bound
    assert phi_value(n, edges, K, h) <= expected_phi(n, edges, K, {})
    assert expected_phi(n, edges, K, dict(enumerate(h))) == phi_value(n, edges, K, h)
    count += 1
print("G  balanced grouping (Lemma 6.1), graphs checked:", count)

# ---- H. Lemma 7.1: splitting vertices of large degree
count = 0
for n, edges in ((5, [(0, 1), (0, 2), (0, 3), (0, 4)]),
                 (5, [(0, 1), (0, 2), (0, 3), (0, 4), (1, 2)]),
                 (4, [(0, 1), (0, 1), (0, 2), (0, 3)]),
                 (5, [(0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (3, 4)])):
    n2, e2, forced, rep = split_high_degree(n, edges)
    deg = [0] * n2
    for u, w in e2:
        deg[u] += 1
        deg[w] += 1
    assert max(deg) <= 3 and len(e2) <= 3 * len(edges)
    assert EdgeModel(n2, e2, forced).value() == phi_direct(n, edges), (n, edges)
    if len(e2) <= 8:
        assert VertexModel(n2, e2, forced, rep).value() == psi_direct(n, edges), (n, edges)
    count += 1
print("H  degree reduction (Lemma 7.1), graphs checked:", count)

# ---- I. two worked examples quoted in the paper
K4 = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
t = tutte_bicircular_bruteforce(4, K4)
bases = sum(c for (i, j), c in t.items() if i == 0 and j == 0)
indep = sum(c for (i, j), c in t.items() if j == 0)
print("I  B(K4): bases =", bases, " independent sets =", indep,
      " induced pseudoforests of K4 by order:",
      [sum(c for (s, _), c in psi_direct(4, K4).items() if s == k) for k in range(5)])
print("all checks passed")

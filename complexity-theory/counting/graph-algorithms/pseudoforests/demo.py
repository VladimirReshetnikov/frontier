"""Small demonstration: the bicircular Tutte data and the pseudoforest deletion counts of two graphs,
computed twice -- from the definitions (pfcore) and from the signed local sums (models).
Run:  python3 -B demo.py"""
from pfcore import phi_direct, psi_direct, xminus1_to_xpow, tree_components
from models import EdgeModel, VertexModel

GRAPHS = {
    "K4": (4, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]),
    "C5 with a chord": (5, [(0, 1), (1, 2), (2, 3), (3, 4), (0, 4), (0, 2)]),
}
for name, (n, edges) in GRAPHS.items():
    signed = EdgeModel(n, edges).value()
    assert signed == phi_direct(n, edges)
    N = xminus1_to_xpow(signed)                      # N[(j, k)] = #{A : |A| = j, t(A) = k}
    tG = tree_components(n, edges)
    bases = N.get((n - tG, tG), 0)
    indep = sum(c for (j, k), c in N.items() if j == n - k)
    spanning = sum(c for (j, k), c in N.items() if k == tG)
    psi = VertexModel(n, edges).value()
    assert psi == psi_direct(n, edges)
    by_size = [sum(c for (s, _), c in psi.items() if s == k) for k in range(n + 1)]
    deletion = [by_size[n - k] for k in range(n + 1)]
    print(name)
    print("  N(j,k) =", dict(sorted(N.items())))
    print("  B(G): bases", bases, " independent sets", indep, " spanning sets", spanning)
    print("  pseudoforest deletion sets by size k = 0..n:", deletion,
          " minimum size:", next(k for k in range(n + 1) if deletion[k]))

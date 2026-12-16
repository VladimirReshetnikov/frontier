#!/usr/bin/env python3
"""
Checks for Theorem 5.1 (coding versus routing) on concrete circuit graphs.

For the gate-level shifter (with a stand-in multiplier) we build the network
G of the fan-out-reduced circuit and verify the steps of the proof:

  (a) fan-out reduction (Lemma 2.1): maximum degree <= 4, at most 2s + n copy
      vertices, |E| <= 4s + 2n, where s is the number of gates;
  (b) coding: the network is run as a network code, edge by edge, with the
      control vertices emitting the bits of k; every sink t_{(i+k) mod n}
      must receive the message of s_i.  All k are tried for n <= 64, a sample
      of k (including the k chosen in (d)) for larger n; 256 random message
      vectors each;
  (c) ball growth: fewer than 2*3^rho vertices within distance rho;
  (d) averaging: some shift k has  sum_i dist(s_i, t_{i+k}) >= (n - sqrt n)(rho*+1),
      where rho* = floor(log_3(sqrt(n)/2));
  (e) hence the routing rate for that pairing is at most |E| / sum_i dist.

The stand-in multipliers have n^2 or n^1.585 gates, so the numerical rate
bound in (e) is NOT below 1 here; the asymptotic gap needs the imported
circuits.  What is checked is the argument, not the asymptotics.
"""
import math, random
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import breadth_first_order
from circuits import fanout_reduced_network, simulate_network
from shifter import build_shifter


def bfs_dist(A, src, nv):
    order, pred = breadth_first_order(A, src, directed=False, return_predecessors=True)
    dist = np.full(nv, -1, dtype=np.int64)
    dist[src] = 0
    for v in order[1:]:
        dist[v] = dist[pred[v]] + 1
    return dist


def analyse(n, mult):
    c, x, k, y, lam = build_shifter(n, mult)
    s = c.size()
    net = fanout_reduced_network(c, y)
    nv, edges, sinks = net["nv"], net["edges"], net["sinks"]
    E = len(edges)
    # (a)
    deg = np.zeros(nv, dtype=np.int64)
    outdeg = np.zeros(nv, dtype=np.int64)
    for u, v in edges:
        deg[u] += 1; deg[v] += 1; outdeg[u] += 1
    assert deg.max() <= 4 and outdeg.max() <= 2, (deg.max(), outdeg.max())
    assert net["ncopies"] <= 2 * s + n and E <= 4 * s + 2 * n, (net["ncopies"], E, s)
    assert len(set(x) | set(sinks)) == 2 * n                      # sources and sinks are distinct vertices
    # (c), (d)
    rows = [u for u, v in edges] + [v for u, v in edges]
    cols = [v for u, v in edges] + [u for u, v in edges]
    A = csr_matrix((np.ones(2 * E, dtype=np.int8), (rows, cols)), shape=(nv, nv))
    Dst = np.zeros((n, n), dtype=np.int64)
    for i in range(n):
        d = bfs_dist(A, x[i], nv)
        cum = np.cumsum(np.bincount(d[d >= 0]))
        for rho in range(len(cum)):
            assert cum[rho] < 2 * 3 ** rho, (n, i, rho, cum[rho])
        Dst[i] = d[sinks]
        assert (Dst[i] > 0).all()
    sums = [int(sum(Dst[i, (i + kk) % n] for i in range(n))) for kk in range(n)]
    kbest = max(range(n), key=lambda kk: sums[kk])
    rho_star = math.floor(math.log(math.sqrt(n) / 2, 3)) if n >= 4 else -1
    lower = (n - math.sqrt(n)) * (rho_star + 1)
    assert sums[kbest] >= sum(sums) / n >= lower - 1e-9
    # (b)
    rng = random.Random(n)
    nvec = 256
    ks = list(range(n)) if n <= 64 else sorted({kbest, 0, 1, n - 1} | {rng.randrange(n) for _ in range(12)})
    mask = (1 << nvec) - 1
    for kk in ks:
        xw = [rng.getrandbits(nvec) for _ in range(n)]
        kw = [mask if (kk >> j) & 1 else 0 for j in range(lam)]
        received = simulate_network(c, net, xw + kw, nvec)
        for i in range(n):
            assert received[(i + kk) % n] == xw[i], (n, kk, i)
    return dict(n=n, mult=mult, gates=s, V=nv, E=E, maxdeg=int(deg.max()), coded=len(ks),
                max_sum_dist=sums[kbest], lemma_lower=round(lower, 1), rate_bound=round(E / sums[kbest], 2))


def main():
    print(f"{'n':>4} {'mult':>10} {'gates s':>8} {'|V|':>7} {'|E|':>7} {'4s+2n':>7} {'maxdeg':>6} "
          f"{'k coded':>7} {'max_k sum dist':>14} {'lemma bound':>11} {'|E|/sum':>8}")
    for n, mults in ((8, ("schoolbook", "karatsuba")), (16, ("schoolbook", "karatsuba")),
                     (32, ("schoolbook", "karatsuba")), (64, ("schoolbook", "karatsuba")),
                     (128, ("schoolbook", "karatsuba")), (256, ("schoolbook", "karatsuba")),
                     (512, ("karatsuba",))):
        for mult in mults:
            r = analyse(n, mult)
            print(f"{r['n']:>4} {r['mult']:>10} {r['gates']:>8} {r['V']:>7} {r['E']:>7} {4*r['gates']+2*r['n']:>7} "
                  f"{r['maxdeg']:>6} {r['coded']:>7} {r['max_sum_dist']:>14} {r['lemma_lower']:>11} {r['rate_bound']:>8}")
    print("ALL GRAPH CHECKS PASSED (degree <= 4, |E| <= 4s+2n, coding scheme delivers every message, ball growth, averaging)")


if __name__ == "__main__":
    main()

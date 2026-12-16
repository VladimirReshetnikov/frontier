#!/usr/bin/env python3
"""Construct the simple cubic voltage base and test small derived covers.

    python3 cubic_base.py                 # exact verification
    python3 cubic_base.py 3 2             # (prime, period) -> JSON on stdout

Each outgoing oriented base edge [u,v,dx,dy] joins (u,x,y) to
(v,x+dx,y+dy) modulo the chosen level size. Edges are undirected.
"""
import argparse
import json
from itertools import combinations
from math import isqrt
from verify_periods import add_mod_three, primal_nullity, steps


def port_gadget(p):
    """A simple almost-cubic graph whose final vertex is its port."""
    if p >= 5:
        size = 4
        edges = list(combinations(range(size), 2))
        split = (0, 1)
    else:
        size = 6
        edges = [(0, 1), (1, 2), (0, 2), (3, 4), (4, 5), (3, 5),
                 (0, 3), (1, 4), (2, 5)]
        split = (0, 3) if p == 2 else (0, 1)
    edges.remove(split)
    edges.extend((u, size) for u in split)
    return size+1, edges


def cubic_base(p, t):
    """Return (number of vertices, list of voltage-labelled undirected edges)."""
    if p < 2 or any(p % j == 0 for j in range(2, isqrt(p)+1)) or t < 1:
        raise ValueError("Expected a prime p and a positive period t")
    displacements = steps(p, t)
    voltages = [(s, 0) for s in displacements] + [(0, s) for s in displacements]
    ports = 2*len(voltages)
    edges = [(2*i, 2*i+1, dx, dy) for i, (dx, dy) in enumerate(voltages)]
    size = ports
    fill = [0, ports-1]
    for u in range(ports-1):
        inner = list(range(size, size+p-1))
        path = [u] + inner + [u+1]
        edges.extend((a, b, 0, 0) for a, b in zip(path, path[1:]))
        size += len(inner)
        fill.extend(inner)
    vcount, gadget = port_gadget(p)
    for u in fill:
        edges.extend((a+size, b+size, 0, 0) for a, b in gadget)
        edges.append((u, size+vcount-1, 0, 0))
        size += vcount
    return size, edges


def derived_adjacency(size, edges, q):
    """Validate simplicity while materializing the derived graph."""
    adj = [set() for _ in range(size*q*q)]
    for u, v, dx, dy in edges:
        for x in range(q):
            for y in range(q):
                a = (u*q+x)*q+y
                b = (v*q+(x+dx) % q)*q+(y+dy) % q
                assert a != b and b not in adj[a], "loop or parallel edge"
                adj[a].add(b)
                adj[b].add(a)
    assert all(len(row) == 3 for row in adj)
    seen = {0}
    stack = [0]
    while stack:
        new = adj[stack.pop()] - seen
        stack.extend(new)
        seen.update(new)
    assert len(seen) == len(adj)
    return adj


def cubic_nullity(adj, p):
    """Eliminate the Laplacian of an explicitly materialized cubic graph."""
    basis = {}
    for i in reversed(range(len(adj))):
        neighbors = adj[i]
        mask = sum(1 << j for j in neighbors)
        if p == 2:
            row = mask | (1 << i)
            while row:
                bit = 1 << (row.bit_length()-1)
                if bit not in basis:
                    basis[bit] = row
                    break
                row ^= basis[bit]
        else:
            assert p == 3
            row = (0, mask)  # diagonal 3 is zero, neighbors carry -1
            while row != (0, 0):
                occupied = row[0] | row[1]
                bit = 1 << (occupied.bit_length()-1)
                if bit not in basis:
                    basis[bit] = row if bit & row[0] else row[::-1]
                    break
                pivot = basis[bit]
                row = add_mod_three(row, pivot[::-1] if bit & row[0] else pivot)
    return len(adj) - len(basis)


def check():
    print("Exact simple-cubic cover checks (all graphs connected)")
    print(" p  t  n   base vertices   cover vertices   cubic p-rank   bouquet p-rank")
    for p, t, n in [(2, 1, 1), (2, 2, 2), (2, 1, 3), (3, 1, 1), (3, 1, 2)]:
        size, edges = cubic_base(p, t)
        derived_adjacency(size, edges, 1)
        adj = derived_adjacency(size, edges, p**n)
        r = cubic_nullity(adj, p)-1
        expected = primal_nullity(p, t, n)-1
        assert r == expected
        print(f"{p:2} {t:2} {n:2} {size:15} {len(adj):16} {r:14} {expected:16}")
    # Check p>=5 base gadget and dependence of topology on p alone.
    size, edges = cubic_base(5, 1)
    derived_adjacency(size, edges, 1)
    for p in [2, 3, 5]:
        n1, e1 = cubic_base(p, 1)
        n2, e2 = cubic_base(p, 4)
        assert n1 == n2 and [e[:2] for e in e1] == [e[:2] for e in e2]
    print("All checks passed.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("p", type=int, nargs="?")
    parser.add_argument("t", type=int, nargs="?")
    args = parser.parse_args()
    if args.p is None and args.t is None:
        check()
    elif args.p is None or args.t is None:
        parser.error("provide both prime and period, or neither")
    else:
        size, edges = cubic_base(args.p, args.t)
        print(json.dumps({"prime": args.p, "period": args.t, "vertex_count": size,
                          "edge_format": ["u", "v", "dx", "dy"], "edges": edges}))


if __name__ == "__main__":
    main()

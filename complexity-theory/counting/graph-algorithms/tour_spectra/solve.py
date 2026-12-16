"""Tiny demonstrator of the output-sensitive tour-cost algorithm.

Input: a square JSON matrix of signed integers with null for absent arcs.
The default solver enumerates the tours inside each host. --transform
uses the blocked signed sum and ring projection with exhaustive contraction.
Use tiny instances. No fast contraction theorem is implemented.
"""
import argparse
import json
from functools import lru_cache
from tour_lab import (tours, hosts, pieces, signed_terms, recover_coefficients,
                      recover, modular_model)


def network_oracle(n, graph, q, r):
    """Keep witnesses per residue. Count exactly in each host via the transform."""
    F = pieces(n, graph, r, q)
    witnesses = {}
    blocks = [list(range(0,n,2)),list(range(1,n,2))]
    P = 1+(n**n).bit_length()

    @lru_cache(maxsize=None)
    def hist(edges):
        if len(edges) < n:
            return (0,)
        a = {e:graph[e] % q for e in edges}
        terms = list(signed_terms(n,a,blocks))
        if not terms:
            return (0,)
        bound = n*max(a.values())
        return tuple(recover_coefficients(terms,bound,P))

    for H in hosts(F, r):
        for t,c in enumerate(hist(H)):
            if not c or t % q in witnesses:
                continue
            current = H
            for e in H:
                trial = tuple(f for f in current if f != e)
                values = hist(trial)
                if t < len(values) and values[t]:
                    current = trial
            assert len(current) == n
            assert sum(graph[e]%q for e in current) == t
            witnesses[t%q] = current
    return witnesses


def solve(matrix, transform=False, r=None, cross_check=False):
    n = len(matrix)
    if n < 3 or any(len(row)!=n for row in matrix):
        raise ValueError("Expected a square matrix of order at least 3")
    if any(x is not None and type(x) is not int for row in matrix for x in row):
        raise ValueError("Use only integers and null")
    if any(matrix[i][i] is not None for i in range(n)):
        raise ValueError("Use null for every diagonal entry")
    graph = {(i,j):x for i,row in enumerate(matrix) for j,x in enumerate(row)
             if x is not None}
    if r is None:
        r = min(n-1,2)
    if not 1<=r<=n:
        raise ValueError("Require 1 <= r <= n")
    method = network_oracle if transform else modular_model
    cache = {}

    def oracle(q):
        if q not in cache:
            cache[q] = method(n,graph,q,r)
        return cache[q]

    result,p,t = recover(n, graph, oracle)
    if cross_check:
        truth = list(tours(n,graph))
        assert {v for T,v in truth} == set(result)
        assert all((T,v) in truth for v,T in result.items())
    out = []
    for total,T in sorted(result.items()):
        pi = dict(T)
        path = [0]
        for _ in range(n):
            path.append(pi[path[-1]])
        assert len(set(path[:-1])) == n and path[-1] == 0
        out.append(dict(cost=total, tour=path))
    return dict(cap=t, separating_prime=p, checked_primes=sorted(cache),
                distinct=len(out), answers=out)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('matrix')
    parser.add_argument('--transform',action='store_true',
                        help='Use exhaustive network and inverse transform. Very slow.')
    parser.add_argument('--piece-size',type=int)
    parser.add_argument('--check',action='store_true',help='Cross-check by direct search')
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions are required. Remove -O.")
    with open(args.matrix,encoding='utf-8') as f:
        matrix = json.load(f)
    result = solve(matrix,args.transform,args.piece_size,args.check)
    print(json.dumps(result,indent=2))


#!/usr/bin/env python3
"""Finite exact checks for the translate-rank estimates. Requires Python 3 and SymPy."""
from itertools import combinations, product
from math import comb, prod

from sympy import Matrix, Rational as Q, diag, eye, zeros


def finite_survival(x, population, draws):
    """Without-replacement spectral bound at an eigenvalue x of I-A."""
    return prod(max(0, population * x - i) / Q(population - i)
                for i in range(draws))


def mean(values):
    return sum(values) / Q(len(values))


def spectral_codim(survival_eigenvalues, population, draws, replace):
    if replace:
        return sum(x ** draws for x in survival_eigenvalues)
    return sum(finite_survival(x, population, draws)
               for x in survival_eigenvalues)


def scalar_rank(m, q, draws):
    """Per-dimension moment lower bound; m=lower first, q=upper second."""
    b = min(1, q / m)
    return (m / b) * (1 - (1 - b) ** draws)


def noncommuting_orbit():
    # The Klein four-group changes the last two nonzero coordinate signs.
    vectors = [Matrix([1, 2 * s, 3 * t, 0])
               for s, t in product((-1, 1), repeat=2)]
    projectors = [v * v.T / v.dot(v) for v in vectors]
    n = len(vectors)
    d = len(vectors[0])
    a_matrix = sum(projectors, zeros(d)) / n
    assert a_matrix == diag(Q(1, 14), Q(4, 14), Q(9, 14), 0)
    assert projectors[0] * projectors[1] != projectors[1] * projectors[0]
    assert all(p * p == p and p.T == p for p in projectors)

    # For an actual map C with CC*=9P/4, clipping gives D=P.
    raw_mean = Q(9, 4) * a_matrix
    assert (raw_mean**2).trace() >= (a_matrix**2).trace()
    eigenvalues = list((eye(d) - a_matrix).diagonal())
    m = a_matrix.trace() / d
    q = (a_matrix**2).trace() / d
    assert finite_survival(Q(5, 14), 4, 3) == 0

    # Compute each common kernel by exact matrix rank, then enumerate all draws.
    codimension = {}
    for size in range(n + 1):
        for subset in combinations(range(n), size):
            matrix = Matrix.hstack(*(vectors[i] for i in subset)) if subset else zeros(d, 0)
            codimension[subset] = d - matrix.rank()
    print("Noncommuting orbit in dimension 4, with four possible translates.")
    print("A diagonal =", list(a_matrix.diagonal()), "; m =", m, "; q =", q)
    print("t | iid codim | iid spectral upper | distinct codim | distinct spectral upper | moment rank lower")
    for t in range(1, n + 1):
        iid = mean([codimension[tuple(sorted(set(draw)))]
                    for draw in product(range(n), repeat=t)])
        distinct = mean([codimension[draw] for draw in combinations(range(n), t)])
        iid_upper = spectral_codim(eigenvalues, n, t, True)
        distinct_upper = spectral_codim(eigenvalues, n, t, False)
        moment_lower = d * scalar_rank(m, q, t)
        assert iid <= iid_upper <= d - moment_lower
        assert distinct <= distinct_upper <= iid_upper
        if t == 2:
            squares = []
            for p in projectors:
                for r in projectors:
                    commutator = p * r - r * p
                    squares.append((commutator.T * commutator).trace())
            assert 0 < mean(squares) / 2 <= iid_upper - iid
        print(t, iid, iid_upper, distinct, distinct_upper, moment_lower, sep=" | ")


def incidence_orbit():
    # Target coordinates are the 3-subsets of seven points and 35 inactive axes.
    # Image j contains those active coordinates whose indexing set contains j.
    n, k = 7, 3
    coordinates = list(combinations(range(n), k))
    active = len(coordinates)
    d = 2 * active
    images = [{u for u, subset in enumerate(coordinates) if j in subset}
              for j in range(n)]
    assert {len(image) for image in images} == {15}
    s, a, z = 20, Q(3, 4), Q(9, 8)
    m, q = a * s / d, z * Q(s, d)**2
    assert q / m == Q(k, n) and m**2 / q == Q(active, d)
    survival = [Q(n-k, n)] * active + [Q(1)] * (d - active)

    print("\nCyclic incidence orbit N=7, k=3, s=20, d=70, a=3/4, z=9/8.")
    print("t | rank of EVERY distinct selection | iid expected rank | finite-population spectral rank lower")
    for t in range(n + 1):
        ranks = {len(set().union(*(images[j] for j in selection)))
                 for selection in combinations(range(n), t)}
        missing = Q(comb(n-k, t), comb(n, t))
        exact_rank = active * (1 - missing)
        assert ranks == {exact_rank}
        finite_lower = d - spectral_codim(survival, n, t, False)
        assert exact_rank == finite_lower
        iid_rank = active * (1 - Q(n-k, n)**t)
        assert iid_rank == d * scalar_rank(m, q, t)
        print(t, exact_rank, iid_rank, finite_lower, sep=" | ")


if __name__ == "__main__":
    noncommuting_orbit()
    incidence_orbit()
    print("\nAll comparisons and equalities passed in exact arithmetic.")

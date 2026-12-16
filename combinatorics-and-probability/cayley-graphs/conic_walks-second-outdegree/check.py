#!/usr/bin/env python3
"""Exact finite checks for the first two connected outdegrees.

Run with Python 3.8+ from the directory containing this file:
    python3 check.py                 # print the reproducible JSON report
    python3 check.py > checks.json   # regenerate the supplied report

No packages, network, randomized choices, or floating-point arithmetic are used.
Run without -O so all assertions execute. Eigenvalues are recorded as signed
integer multiples of the Gauss sum tau = i sqrt(p). These checks supplement
the general proof by testing concrete finite instances.
"""
import itertools
import json
from collections import Counter
from math import gcd


PRIMES = (3, 7, 11, 19, 23, 31)


def directions(p, dimension):
    """Represent each projective point by a vector with first nonzero entry 1."""
    for pivot in range(dimension):
        for tail in itertools.product(range(p), repeat=dimension - pivot - 1):
            yield (0,) * pivot + (1,) + tail


def character(p):
    squares = {a * a % p for a in range(1, p)}
    return [0] + [1 if a in squares else -1 for a in range(1, p)]


def dot(u, v, p):
    return sum(a * b for a, b in zip(u, v)) % p


def field_rank(vectors, p):
    rows = [list(row) for row in vectors]
    rank = 0
    for col in range(len(rows[0]) if rows else 0):
        pivot = next((i for i in range(rank, len(rows)) if rows[i][col] % p), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        inv = pow(rows[rank][col], -1, p)
        rows[rank] = [entry * inv % p for entry in rows[rank]]
        for i in range(rank + 1, len(rows)):
            factor = rows[i][col]
            rows[i] = [(a - factor * b) % p for a, b in zip(rows[i], rows[rank])]
        rank += 1
    return rank


def conic_positive(p):
    """Generate the positive directions as all nonzero outer squares vv^T."""
    return {(x*x % p, x*y % p, y*y % p)
            for x in range(p) for y in range(p) if x or y}


def conic_check(p):
    chi = character(p)
    plus = conic_positive(p)
    minus = {tuple(-a % p for a in v) for v in plus}
    assert len(plus) == (p*p - 1)//2 and not plus.intersection(minus)
    assert field_rank(plus, p) == 3
    curve = [(1, t, t*t % p) for t in range(p)] + [(0, 0, 1)]
    counts = Counter({0: 1})  # the trivial character
    tangent_points = 0
    for u in directions(p, 3):
        a, b, c = u
        delta = (b*b - 4*a*c) % p
        expected = p * chi[c or a] if delta == 0 else 0
        tangent_points += int(delta == 0)
        score = sum(chi[dot(u, v, p)] for v in curve)
        assert score == expected

        # For lambda(u) = sum_{x in plus}(zeta^<u,x> - zeta^-<u,x>),
        # compute its signed integer coefficient at *every* power of zeta.
        # The identities below verify equality to score*tau even before
        # passing to the cyclotomic quotient ring.
        residues = [0] * p
        for x, y, z in plus:
            residues[(a*x + b*y + c*z) % p] += 1
        coeff = [residues[j] - residues[-j % p] for j in range(p)]
        assert coeff == [score * chi[j] for j in range(p)]

        # Every nonzero covector is k*u once. Rescaling permutes the powers
        # of zeta. Read off the coefficient at zeta^1 from that permutation.
        for k in range(1, p):
            scaled_score = coeff[pow(k, -1, p)]
            assert scaled_score == chi[k] * expected
            counts[scaled_score] += 1
    expected_counts = Counter({-p: len(plus), 0: p**3 - 2*len(plus), p: len(plus)})
    assert tangent_points == p + 1 and counts == expected_counts
    return {"p": p, "outdegree": len(plus), "rank_of_positive_steps": 3,
            "tangent_projective_covectors": tangent_points,
            "spectrum_in_units_of_tau": dict(sorted(counts.items()))}


def triangle_check(p):
    """Use the cubic xyz = 0 and polynomial x^d + y^d + z^d."""
    chi = character(p)
    squares = sorted({a * a % p for a in range(1, p)})
    curve = [v for t in squares for v in
             ((1, -t % p, 0), (0, 1, -t % p), (-t % p, 0, 1))]
    plus = {tuple(a * x % p for x in v) for v in curve for a in squares}
    minus = {tuple(-x % p for x in v) for v in plus}
    assert len(plus) == 3 * len(squares)**2 and not plus.intersection(minus)
    assert field_rank(plus, p) == 3
    counts = Counter({0: 1})
    active = 0
    for u in directions(p, 3):
        score = sum(chi[dot(u, v, p)] for v in curve)
        assert score in (-p, 0, p)
        assert score == -p * (int(u in plus) - int(u in minus))
        residues = [0] * p
        for v in plus:
            residues[dot(u, v, p)] += 1
        coeff = [residues[j] - residues[-j % p] for j in range(p)]
        assert coeff == [score * chi[j] for j in range(p)]
        active += int(score != 0)
        for k in range(1, p):
            counts[chi[k] * score] += 1
    assert active == len(curve)
    assert counts == {-p: len(plus), 0: p**3 - 2 * len(plus), p: len(plus)}
    return {"p": p, "outdegree": len(plus), "rank_of_positive_steps": 3,
            "active_projective_covectors": active,
            "fourier_eigenvalue_in_units_of_tau": -p,
            "spectrum_in_units_of_tau": dict(sorted(counts.items()))}


def exhaustive_three():
    """Test all signed projective symbols through the second connected degree."""
    p = 3
    reps = list(directions(p, 3))
    chi = character(p)
    columns = [tuple(chi[dot(u, v, p)] for u in reps) for v in reps]
    records = []
    for size in range(6):
        tested = divisible = connected = 0
        connected_supports = set()
        for support in itertools.combinations(range(len(reps)), size):
            spans = field_rank([reps[i] for i in support], p) == 3
            for signs in itertools.product((1, -1), repeat=size):
                tested += 1
                if not support:  # omit the edgeless graph from the spacing count
                    continue
                scores = [sum(s * columns[i][j] for i, s in zip(support, signs))
                          for j in range(len(reps))]
                if any(score % p for score in scores):
                    continue
                divisible += 1
                if spans:
                    connected += 1
                    connected_supports.add(support)
                    assert max(map(abs, scores)) == 3  # exact spacing
        records.append({"outdegree": size, "symbols_tested": tested,
                        "nonempty_divisible_symbols": divisible,
                        "connected_divisible_symbols": connected,
                        "connected_projective_supports": len(connected_supports)})
    assert [r["symbols_tested"] for r in records] == [1, 26, 312, 2288, 11440, 41184]
    assert [r["nonempty_divisible_symbols"] for r in records] == [0, 0, 0, 104, 468, 1404]
    assert [r["connected_divisible_symbols"] for r in records] == [0, 0, 0, 0, 468, 1404]
    assert records[4]["connected_projective_supports"] == 234
    return records


def ternary_example(plus):
    """At p=3, (zeta^j-zeta^-j)/tau is precisely chi(j)."""
    p = 3
    rank = field_rank(plus, p)
    assert rank == 4 and not plus.intersection({tuple(-a % p for a in v) for v in plus})
    counts = Counter()
    for u in itertools.product(range(p), repeat=4):
        counts[sum((0, 1, -1)[dot(u, v, p)] for v in plus)] += 1
    spacing = 0
    for score in counts:
        spacing = gcd(spacing, abs(score))
    return {"outdegree": len(plus), "rank_of_positive_steps": rank,
            "spectral_spacing_in_units_of_tau": spacing,
            "spectrum_in_units_of_tau": dict(sorted(counts.items()))}


def rank_four_checks():
    plus = {v + (a,) for v in conic_positive(3) for a in range(3)}
    pullback = ternary_example(plus)
    assert pullback["spectrum_in_units_of_tau"] == {-9: 4, 0: 73, 9: 4}
    simplex = {tuple(int(i == j) for j in range(4)) for i in range(4)} | {(2, 2, 2, 2)}
    circuit = ternary_example(simplex)
    assert circuit["spectral_spacing_in_units_of_tau"] == 3
    # The five ternary steps below realize the second connected degree on
    # the three-dimensional quotient and hence its full preimage in rank four.
    five = {(1, 0, 0), (2, 1, 0), (2, 2, 0), (2, 0, 1), (2, 0, 2)}
    second = ternary_example({v + (a,) for v in five for a in range(3)})
    assert second["spectrum_in_units_of_tau"] == {-9: 5, 0: 71, 9: 5}
    # A second rank-four example is dual to the full four-dimensional
    # simplex. Its normalized character transform gives the positive steps.
    dual = set()
    for u in itertools.product(range(3), repeat=4):
        score = sum((0, 1, -1)[dot(u, v, 3)] for v in simplex)
        if score == 3:
            dual.add(u)
    dual_circuit = ternary_example(dual)
    assert dual_circuit["outdegree"] == 15
    assert dual_circuit["spectrum_in_units_of_tau"] == {-9: 5, 0: 71, 9: 5}
    return {"full_preimage_of_the_conic": pullback,
            "full_preimage_of_five_ternary_steps": second,
            "four_unit_vectors_and_minus_their_sum": circuit,
            "dual_of_the_four_dimensional_simplex": dual_circuit}


def main():
    if not __debug__:
        raise SystemExit("Run without -O; all proof cross-checks require assertions.")
    results = {"conic_spectra": [conic_check(p) for p in PRIMES],
               "cubic_triangle_spectra": [triangle_check(p) for p in PRIMES if p >= 7],
               "all_ternary_symbols_through_outdegree_five": exhaustive_three(),
               "rank_four_at_p_three": rank_four_checks()}
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()

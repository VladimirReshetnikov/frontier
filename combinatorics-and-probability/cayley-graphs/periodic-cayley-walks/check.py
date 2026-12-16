"""Check spectra of each finite-field building block and the incidence constraints."""
from collections import Counter
from itertools import product
from math import comb, gcd
import json


def score_counts(points, prime):
    squares = {i * i % prime for i in range(1, prime)}

    def character(value):
        residue = value % prime
        if not residue:
            return 0
        return 1 if residue in squares else -1

    dimension = len(points[0][0])
    counts = Counter()
    for covector in product(range(prime), repeat=dimension):
        score = sum(sign * character(sum(a*b for a, b in zip(covector, vector)))
                    for vector, sign in points)
        counts[score] += 1
    assert gcd(*counts) == prime
    n = len(points)
    assert sum(k*k*v for k, v in counts.items()) == (prime-1)*prime**(dimension-1)*n
    return dict(sorted(counts.items()))


def cycle(prime):
    points = []
    for i in range(4):
        for square in sorted({k*k % prime for k in range(1, prime)}):
            row = [0]*4
            row[i], row[(i+1) % 4] = 1, -square
            points.append((row, 1))
    return points


def incidence():
    counts = []
    # The nonnegative incidence vectors permitted by the four linear equations.
    for n4 in range(78):
        for n2 in range(78-n4):
            n0 = 77-n4-n2
            for n3 in range(324):
                n1 = 323-n3
                v = (n0, n1, n2, n3, n4)
                if sum(j*a for j, a in enumerate(v)) != 627:
                    continue
                if sum(comb(j, 2)*a for j, a in enumerate(v)) != 440:
                    continue
                assert n2 == 8 and n3+2*n4 == 144
                excess = sum(comb(j, 3)*a for j, a in enumerate(v))-165
                if excess >= 0 and excess % 7 == 0:
                    triples = excess//7
                    assert triples % 2 == 1
                    counts.append(triples)
    assert counts
    return counts


def eleven_incidence():
    # N_even=209, N_odd=1255. Eliminate N0,N1 from first/second incidences.
    points = 19
    prime = 11
    active = prime * points
    total = 1 + prime + prime**2 + prime**3
    point_plane_flags = points * (1 + prime + prime**2)
    pair_plane_flags = comb(points, 2) * (prime + 1)
    first_half = (point_plane_flags - (total - active)) // 2
    plane_threes_plus_twice_fours = (pair_plane_flags - first_half) // 2
    forced_twos = first_half - plane_threes_plus_twice_fours
    assert forced_twos == -72
    return forced_twos


if __name__ == "__main__":
    conic = [((1, t, t*t % 7), 1) for t in range(7)] + [((0, 0, 1), 1)]
    glued = []
    for (a, b, c), sign in conic[:-1]:
        glued += [((a, b, c, 0, 0), sign), ((0, 0, c, a, b), -sign)]
    results = {
        "rank_2_seven": score_counts([((1, t), 1) for t in range(7)], 7),
        "rank_3_conic_seven": score_counts(conic, 7),
        "rank_4_cycle_seven": score_counts(cycle(7), 7),
        "rank_5_gluing_seven": score_counts(glued, 7),
        "rank_4_cycle_eleven": score_counts(cycle(11), 11),
        "seven_candidate_collinear_triple_counts": incidence(),
        "eleven_impossible_two_point_plane_count": eleven_incidence(),
    }
    print(json.dumps(results, indent=2))

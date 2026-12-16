#!/usr/bin/env python3
"""Exact perturbed-Latin configuration ceiling for the corner-plus-pair model.

Uses the Python standard library only. All comparisons are rational.
The candidate family is all four contacts, all four omitted indices, and
contact weights s in {0, 1/2, 3/4, 1}. Complementary-pair scores are maximized
over every real mixing weight lambda in [0,1], using the exact quadratic.
"""

from fractions import Fraction as F
from itertools import combinations, product
import json

N = tuple(tuple(F(x, 50) for x in row) for row in (
    (-25, 1, 25, 49),
    (1, -25, 49, 25),
    (25, 49, -25, 1),
    (49, 25, 1, -25),
))
P = tuple(tuple(F(int(i == j)) for j in range(4)) for i in range(4))
GRID = (F(0), F(1, 2), F(3, 4), F(1))


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def candidates(role):
    choices, seen = [], set()
    for s in GRID:
        for w in range(4):
            if w == role:
                continue
            q = tuple(s * N[role][j] + (1 - s) * P[w][j] for j in range(4))
            if q not in seen:
                seen.add(q)
                choices.append((q, s, w))
    return choices


def check_corners():
    options = [candidates(i) for i in range(4)]
    require(all(len(o) == 10 for o in options), "NOPT10 candidate counts")
    tested = valid = attaining = 0
    maximum, winner = F(-1), None
    for omitted in range(4):
        roles = tuple(i for i in range(4) if i != omitted)
        for choices in product(*(options[i] for i in roles)):
            tested += 1
            q = [choice[0] for choice in choices]
            gaps = tuple(tuple(q[x][roles[y]] - q[y][roles[y]] for y in range(3))
                         for x in range(3))
            if any(g < 0 for row in gaps for g in row):
                continue
            valid += 1
            T = (gaps[0][1] * gaps[1][2] * gaps[2][0]
                 + gaps[0][2] * gaps[2][1] * gaps[1][0])
            if T > maximum:
                maximum, attaining = T, 1
                winner = {
                    "omitted": omitted,
                    "roles": roles,
                    "points": [{"role": i, "contact_weight": str(choice[1]),
                                "vertex": choice[2]}
                               for i, choice in zip(roles, choices)],
                    "gap_matrix": [[str(g) for g in row] for row in gaps],
                }
            elif T == maximum:
                attaining += 1
    require(tested == 4000, "all four Cartesian products tested")
    require(maximum == F(962, 625), "exact corner maximum")
    return {"tested": tested, "admissible": valid,
            "maximum": str(maximum), "attaining": attaining, "winner": winner}


def maximum_pair_score(b, c):
    """Maximize (1+lambda*b)(1+(1-lambda)*c) on [0,1]."""
    candidates = {F(0), F(1)}
    if b * c > 0:
        stationary = (b - c + b * c) / (2 * b * c)
        if 0 <= stationary <= 1:
            candidates.add(stationary)
    evaluated = [(1 + t * b) * (1 + (1 - t) * c) for t in candidates]
    maximum = max(evaluated)
    maximizers = sorted(t for t in candidates
                        if (1 + t * b) * (1 + (1 - t) * c) == maximum)
    return maximum, maximizers


def main():
    require(all(sum(row) == 1 for row in N), "barycentric row sums")
    require(all(N[i][i] == -F(1, 2) for i in range(4)), "four equal depths")
    require(all(-F(1, 2) <= x <= 1 for row in N for x in row), "coordinate bounds")
    rows = P + N
    excursions = {(i, j): -min(row[i] + row[j] for row in rows)
                  for i, j in combinations(range(4), 2)}
    require(excursions == {(0, 1): F(12, 25), (0, 2): F(0), (0, 3): F(0),
                          (1, 2): F(0), (1, 3): F(0), (2, 3): F(12, 25)},
            "exact six pair excursions")
    pair_results = []
    for left, right in (((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))):
        score, maximizers = maximum_pair_score(excursions[left], excursions[right])
        pair_results.append({"pairs": (left, right), "maximum": str(score),
                             "maximizing_weights_among_endpoints_and_stationary_points":
                             [str(t) for t in maximizers]})
    require(max(F(result["maximum"]) for result in pair_results) == F(961, 625),
            "overall complementary-pair maximum")

    # The opposite tetrahedron 3P encloses H=conv(P,c_0,...,c_3), has volume
    # 72, and its facet z_0=-1/2 has centroid -v_0 with the following row.
    # H meets this plane at c_0 alone, so that facet centroid is outside H.
    # Hence 3P is not minimum by the facet-centroid lemma. Since -3P also
    # has volume 72, -3P cannot be a minimum enclosure of H either.
    facet_contacts = [row for row in rows if row[0] == -F(1, 2)]
    opposite_centroid = (-F(1, 2), F(1, 2), F(1, 2), F(1, 2))
    require(facet_contacts == [N[0]], "unique contact at opposite facet zero")
    require(opposite_centroid != N[0], "opposite facet centroid is outside H")

    output = {
        "status": "PASS",
        "scope": "ceiling for the relaxed finite corner-plus-pair model",
        "contact_matrix": [[str(x) for x in row] for row in N],
        "contact_weights": [str(s) for s in GRID],
        "corners": check_corners(),
        "pair_excursions": {str(pair): str(value) for pair, value in excursions.items()},
        "complementary_pairs": pair_results,
        "opposite_facet_centroid_barycentric": [str(x) for x in opposite_centroid],
        "unique_contact_on_that_facet": [str(x) for x in N[0]],
        "conclusion": "The largest enumerated corner value is 962/625 and the largest complementary-pair mixing score is 961/625, both less than 31/20; the fixed tetrahedron S is not a minimum enclosure of this hull.",
    }
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()

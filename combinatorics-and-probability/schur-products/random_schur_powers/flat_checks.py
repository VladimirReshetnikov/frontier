"""Exact small checks for normal-space intersections and the binary weight gap.

Run with Python 3.10 or later. The printed report is flat_checks.txt.
All sets of points in F_2^k are represented by integer bit masks.
"""
from collections import Counter
from itertools import combinations
from math import prod


def normal_spaces(k, d):
    """Enumerate subspaces by closing each independent basis under addition."""
    planes = {frozenset({0})}
    for _ in range(d):
        enlarged = set()
        for plane in planes:
            for x in range(1, 1 << k):
                if x not in plane:
                    enlarged.add(frozenset(plane.union(v ^ x for v in plane)))
        planes = enlarged
    return sorted(planes, key=lambda plane: tuple(sorted(plane)))


def basis(plane):
    vectors = []
    span = {0}
    for x in sorted(plane):
        if x not in span:
            vectors.append(x)
            span |= {v ^ x for v in span}
    return vectors


def gauss(k, d):
    return prod((1 << k) - (1 << i) for i in range(d)) // prod(
        (1 << d) - (1 << i) for i in range(d)
    )


def flat_checks(k, d):
    space_size = 1 << k
    flat_size = 1 << (k - d)
    planes = normal_spaces(k, d)
    assert len(planes) == gauss(k, d)
    cosets = []
    for plane in planes:
        normals = basis(plane)
        masks = [0] * (1 << d)
        for point in range(space_size):
            syndrome = sum(
                (((normal & point).bit_count() & 1) << i)
                for i, normal in enumerate(normals)
            )
            masks[syndrome] |= 1 << point
        assert all(mask.bit_count() == flat_size for mask in masks)
        assert masks[0] & 1 and all(not (mask & 1) for mask in masks[1:])
        cosets.append(masks[1:])

    # Include coincident cosets and disjoint cosets with identical normals.
    # All checks and histogram entries refer to ordered pairs.
    counts = Counter()
    for idx, U in enumerate(planes):
        for jdx, V in enumerate(planes):
            j = len(U & V).bit_length() - 1
            overlap = 1 << (k - 2 * d + j)
            for A in cosets[idx]:
                for B in cosets[jdx]:
                    actual = (A & B).bit_count()
                    assert actual == overlap or (j > 0 and actual == 0)
                    if j == 0:
                        assert actual * space_size == flat_size**2
                    if j == d:
                        assert (actual == flat_size) == (A == B)
                    # rho = (actual*space_size - flat_size^2) /
                    #       (flat_size*(space_size-flat_size)).
                    cov_num = actual * space_size - flat_size**2
                    assert cov_num * ((1 << d) - 1) <= (
                        flat_size * (space_size - flat_size) * ((1 << j) - 1)
                    )
                    counts[j, actual] += 1

    eligible = {mask for row in cosets for mask in row}
    count = gauss(k, d) * ((1 << d) - 1)
    assert len(eligible) == count
    assert sum(counts.values()) == count**2
    for j in range(max(0, 2*d-k), d + 1):
        # Number of V with given dim(U intersection V), for fixed U.
        mates = gauss(d, j) * gauss(k-d, d-j) * (1 << (d-j)**2)
        expected_pairs = len(planes) * mates * ((1 << d) - 1)**2
        assert sum(n for (r, _), n in counts.items() if r == j) == expected_pairs
        if j < d:
            assert 2*d*((1 << j)-1) <= j*((1 << d)+(1 << j)-2)
    print(f"F_2^{k}, codimension {d}: {len(planes)} normal spaces, {count} eligible flats")
    print("  normal overlap, intersection cardinality, number of ordered pairs")
    for (j, actual), multiplicity in sorted(counts.items()):
        print(f"  {j}, {actual}, {multiplicity}")
    return eligible


def weight_check(k, d, eligible):
    rows = []
    for order in range(1, d + 1):
        for variables in combinations(range(k), order):
            product = sum(1 << i for i in variables)
            rows.append(sum(1 << x for x in range(1 << k) if x & product == product))
    # Consecutive Gray-code messages toggle the bit at the least significant
    # nonzero position of the ordinary counter.
    mask = 0
    minimum = 1 << (k-d)
    minimizers = set()
    histogram = Counter()
    for message in range(1, 1 << len(rows)):
        toggled = (message & -message).bit_length() - 1
        mask ^= rows[toggled]
        w = mask.bit_count()
        assert w >= minimum
        if w == minimum:
            minimizers.add(mask)
        else:
            assert 2*w >= 3*minimum
        histogram[w] += 1
    assert minimizers == eligible and histogram[minimum] == len(eligible)
    print(f"  All {sum(histogram.values())} nonzero messages checked (dimension {len(rows)})")
    print(f"  {len(minimizers)} minimum words of weight {minimum}; next weight {sorted(histogram)[1]}")


if __name__ == "__main__":
    print("Finite exact verification, with no probabilistic limit inferred from the tests.")
    square = flat_checks(5, 2)
    weight_check(5, 2, square)
    cube = flat_checks(5, 3)
    weight_check(5, 3, cube)
    print("All assertions passed.")

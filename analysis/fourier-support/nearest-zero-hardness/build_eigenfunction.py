#!/usr/bin/env python3
"""Build the eigenvalue-nine cosine polynomial from a 3-uniform hypergraph.

Input JSON is a list of triples of distinct nonnegative integer vertex labels.
Without an input file the examples are the Fano plane or its one-edge deletion.
Use --json to write every frequency and its exact rational coefficient.
Coordinate indices are zero-based. Every run verifies the full frame identity.
"""
import argparse
from collections import defaultdict
from fractions import Fraction
from itertools import permutations, product
import json


def canonical(entries):
    """Canonical representative of an antipodal pair of sparse vectors."""
    entries = tuple(sorted((i, v) for i, v in entries if v))
    if entries[0][1] < 0:
        return tuple((i, -v) for i, v in entries)
    return entries


def make_polynomial(edges):
    if not edges:
        raise ValueError("At least one triple is required.")
    dim = 9 * len(edges)
    polynomial = defaultdict(Fraction)
    incidence = [Fraction(0)] * dim
    occurrences = defaultdict(list)

    def add_block(coords, normal, weight):
        # Columns of the integer reflection 3I - b b^T.
        for j, coord in enumerate(coords):
            incidence[coord] += weight
            vector = canonical(
                (i_coord, 3 * (i == j) - normal[i] * normal[j])
                for i, i_coord in enumerate(coords)
            )
            polynomial[vector] += weight / 8

    for e, triple in enumerate(edges):
        if (len(triple) != 3 or len(set(triple)) != 3
                or any(type(v) is not int or v < 0 for v in triple)):
            raise ValueError("Every edge must have three distinct nonnegative integer labels.")
        j = 9 * e
        add_block(range(j, j+6), (1, 1, 1, 1, 1, 1), Fraction(1))
        add_block((j+4, j+5, j), (1, -1, -2), Fraction(1))
        for i, vertex in enumerate(triple):
            occurrences[vertex].append((j+i, j+i+6))

    for group in occurrences.values():
        weight = Fraction(1, len(group))
        for (i, aux), (j, _) in permutations(group, 2):
            add_block((i, j, aux), (1, 1, -2), weight)

    for i, used in enumerate(incidence):
        assert used <= 4
        polynomial[((i, 3),)] += 1 - used / 8

    return dim, polynomial


def check_frame(dim, polynomial):
    frame = defaultdict(Fraction)
    for vector, coefficient in polynomial.items():
        assert coefficient > 0
        assert len(vector) <= 6 and sum(v*v for _, v in vector) == 9
        for i, v in vector:
            for j, w in vector:
                frame[i, j] += coefficient * v * w
    assert sum(polynomial.values()) == dim
    assert all(frame[i, i] == 9 for i in range(dim))
    assert all(value == 0 for (i, j), value in frame.items() if i != j)


def example(which):
    edges = [tuple((i+j) % 7 for j in (0, 1, 3)) for i in range(7)]
    return edges[:-1] if which == "fano-minus-one" else edges


def check_example_corners(edges, polynomial):
    passing = 0
    for signs in product((-1, 1), repeat=7):
        edge_signs = [[signs[v] for v in triple] for triple in edges]
        if any(abs(sum(values)) == 3 for values in edge_signs):
            continue
        # All vertices have at least two occurrences in both examples,
        # hence there is only one extension to the gadget coordinates.
        corner = []
        for values in edge_signs:
            corner.extend(values + [-sum(values), values[0], -values[0]] + values)
        assert all(abs(sum(v * corner[i] for i, v in vector)) == 3
                   for vector in polynomial)
        passing += 1
    return passing


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    choice = parser.add_mutually_exclusive_group()
    choice.add_argument("--example", choices=("fano", "fano-minus-one"),
                        default="fano-minus-one")
    choice.add_argument("--input", type=argparse.FileType("r"), metavar="GRAPH.json")
    parser.add_argument("--json", action="store_true", help="emit coefficient list")
    options = parser.parse_args()
    edges = json.load(options.input) if options.input else example(options.example)
    dim, polynomial = make_polynomial(edges)
    check_frame(dim, polynomial)
    if options.json:
        terms = [{"frequency": list(v), "coefficient": str(c)}
                 for v, c in sorted(polynomial.items())]
        print(json.dumps({"dimension": dim, "cosine_terms": terms}, indent=2))
        return
    print(f"{len(edges)} triples; dimension {dim}; {len(polynomial)} distinct cosine terms")
    print("Verified positive coefficients, norm-squared nine, support at most six,")
    print("and exact frequency Gram sum equal to nine times the identity.")
    if not options.input:
        print(f"Baseline zeros recovered from all colorings: {check_example_corners(edges, polynomial)}")


if __name__ == "__main__":
    main()

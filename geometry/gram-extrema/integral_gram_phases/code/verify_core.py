#!/usr/bin/env python3
"""Exact finite checks for the rank-two minor-energy theorem.

This script checks identities, finite examples, and equality witnesses.  Its
finite experiments are NOT a proof of the universal theorem.  All mathematical
calculations use integers; only the optional elapsed-time report is omitted so
that the certificate is deterministic.

Run the complete reproducible finite audit:
    python3 verify_core.py --output verification_core.json

Check one compressed configuration supplied in a JSON file:
    python3 verify_core.py --input columns.json --output result.json

The input JSON is an array of [[x,y], multiplicity] entries, for example
    [[[1,0],2], [[0,1],2], [[1,1],1], [[1,-1],1]]
Repeated entries are aggregated.  Zero vectors, signed/nonprimitive columns,
and zero multiplicities are permitted.  Negative multiplicities are rejected.

No third-party packages are required.
"""

from __future__ import annotations

import argparse
from collections import Counter
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
import json
from math import gcd
from pathlib import Path
import random


SCHEMA = "rank-two-minor-energy-finite-audit-v1"


def determinant(u, v):
    """The signed 2-by-2 determinant of two integer column vectors."""
    return u[0] * v[1] - u[1] * v[0]


def choose_two(n):
    return n * (n - 1) // 2


def canonical_columns(columns):
    """Validate and aggregate compressed integer columns in a stable order."""
    counts = Counter()
    for item in columns:
        if len(item) != 2 or len(item[0]) != 2:
            raise ValueError("Each entry must have the form [[x,y], multiplicity].")
        x, y = item[0]
        multiplicity = item[1]
        if any(type(a) is not int for a in (x, y, multiplicity)):
            raise TypeError("Coordinates and multiplicities must be integers.")
        if multiplicity < 0:
            raise ValueError("Multiplicities must be nonnegative.")
        if multiplicity:
            counts[(x, y)] += multiplicity
    return sorted(counts.items())


def extended_gcd(a, b):
    """Return g,u,v with g=gcd(a,b)>=0 and u*a+v*b=g."""
    old_r, r = abs(a), abs(b)
    old_s, s = 1, 0
    old_t, t = 0, 1
    while r:
        q = old_r // r
        old_r, r = r, old_r - q * r
        old_s, s = s, old_s - q * s
        old_t, t = t, old_t - q * t
    u = old_s if a >= 0 else -old_s
    v = old_t if b >= 0 else -old_t
    assert u * a + v * b == old_r
    return old_r, u, v


def lattice_normalize(columns):
    """Find an actual column-lattice basis and its integral coordinates.

    First construct (b,g) in the column lattice with g=gcd(y_i), maintaining
    a Bezout combination.  Then a=gcd(x_i-(y_i/g)*b) generates its horizontal
    sublattice.  Thus ((a,0),(b,g)) is a lattice basis.  Replacing b by b mod a
    makes the output canonical.  The input must have rank two.
    """
    g, b = 0, 0
    for (x, y), _ in columns:
        new_g, u, v = extended_gcd(g, y)
        b = u * b + v * x
        g = new_g
    assert g > 0, "Rank two implies a nonzero second coordinate."
    a = 0
    for (x, y), _ in columns:
        assert y % g == 0
        a = gcd(a, x - (y // g) * b)
    assert a > 0, "Rank two implies a nonzero horizontal lattice generator."
    b %= a
    normalized = []
    for (x, y), multiplicity in columns:
        q = y // g
        residual = x - q * b
        assert residual % a == 0
        p = residual // a
        assert a * p + b * q == x and g * q == y
        normalized.append(((p, q), multiplicity))
    return [[a, b], [0, g]], normalized


def projective_direction(v):
    """Primitive representative up to sign; the zero vector has no direction."""
    x, y = v
    d = gcd(x, y)
    if not d:
        return None
    x, y = x // d, y // d
    if x < 0 or (x == 0 and y < 0):
        x, y = -x, -y
    return x, y


def has_four_direction_normal_form(columns):
    """Finite check for a signed GL(2,Z) four-direction normal form.

    This checks the configuration, not the universal classification theorem.
    After choosing a unimodular basis among the columns, all nonzero columns
    must be signed members of {e1,e2,e1+e2,e1-e2}.
    """
    allowed = {(1, 0), (0, 1), (1, 1), (1, -1)}
    vectors = [v for v, _ in columns if v != (0, 0)]
    for u, v in combinations(vectors, 2):
        d = determinant(u, v)
        if abs(d) != 1:
            continue
        good = True
        for w in vectors:
            p = determinant(w, v) // d
            q = determinant(u, w) // d
            if gcd(p, q) != 1 or projective_direction((p, q)) not in allowed:
                good = False
                break
        if good:
            return True
    return False


def analyze_configuration(columns, check_structure=True):
    """Return exact invariants, lattice normalization, and a defect certificate."""
    columns = canonical_columns(columns)
    n = sum(m for _, m in columns)
    z = sum(choose_two(m) for _, m in columns)
    t, D, sum_squared_minors = 0, 0, 0
    for (u, mu), (v, mv) in combinations(columns, 2):
        d = determinant(u, v)
        weight = mu * mv
        if d == 0:
            z += weight
        else:
            t += weight
        D = gcd(D, d)
        sum_squared_minors += weight * d * d
    assert z + t == choose_two(n)

    xx = sum(m * v[0] ** 2 for v, m in columns)
    xy = sum(m * v[0] * v[1] for v, m in columns)
    yy = sum(m * v[1] ** 2 for v, m in columns)
    gram_determinant = xx * yy - xy * xy
    assert gram_determinant == sum_squared_minors, "Cauchy--Binet failed."
    result = {
        "columns": [[list(v), m] for v, m in columns],
        "n": n,
        "z": z,
        "t": t,
        "minor_gcd_D": D,
        "gram_matrix": [[xx, xy], [xy, yy]],
        "gram_determinant": gram_determinant,
        "sum_squared_minors": sum_squared_minors,
        "rank": 2 if D else int(any(v != (0, 0) for v, _ in columns)),
    }
    if not D:
        assert t == 0 and gram_determinant == 0
        result.update({"energy_E": None, "normalization": None,
                       "status": "rank-deficient; normalized theorem not applied"})
        return result

    assert gram_determinant % (D * D) == 0
    E = gram_determinant // (D * D)
    basis, normalized = lattice_normalize(columns)
    assert determinant((basis[0][0], basis[1][0]),
                       (basis[0][1], basis[1][1])) == D

    parity = [0, 0, 0, 0]
    for (x, y), m in normalized:
        parity[(x % 2) + 2 * (y % 2)] += m
    odd_by_classes = parity[1] * parity[2] + parity[1] * parity[3] + parity[2] * parity[3]
    odd, even_nonzero, odd_surplus, even_surplus, normalized_gcd = 0, 0, 0, 0, 0
    normalized_energy = 0
    for i, ((u, mu), (v, mv)) in enumerate(combinations(normalized, 2)):
        d = determinant(u, v)
        weight = mu * mv
        normalized_gcd = gcd(normalized_gcd, d)
        normalized_energy += weight * d * d
        if d % 2:
            odd += weight
            odd_surplus += weight * (d * d - 1)
        elif d:
            even_nonzero += weight
            even_surplus += weight * (d * d - 4)
    assert normalized_gcd == 1
    assert normalized_energy == E
    assert odd == odd_by_classes
    assert odd + even_nonzero == t
    assert min(odd_surplus, even_surplus) >= 0

    max_odd = n * n // 3
    parity_bound = 4 * t - 3 * max_odd
    lower_bound = max(t, parity_bound)
    parity_deficit = max_odd - odd
    defect = E - parity_bound
    certificate_defect = 3 * parity_deficit + odd_surplus + even_surplus
    assert parity_deficit >= 0
    assert defect == certificate_defect
    assert E >= lower_bound
    assert E - t == 3 * even_nonzero + odd_surplus + even_surplus

    directions = {projective_direction(v) for v, _ in normalized if v != (0, 0)}
    structure = {"nonzero_projective_directions": len(directions)}
    if check_structure and E == t:
        assert len(directions) <= 3
        assert all(gcd(*v) == 1 for v, _ in normalized if v != (0, 0))
        structure["unit_minor_direction_check"] = "passed"
    if check_structure and defect == 0:
        assert parity[0] == 0
        assert max(parity[1:]) - min(parity[1:]) <= 1
        assert len(directions) <= 4
        assert has_four_direction_normal_form(normalized)
        structure["zero_parity_defect_normal_form_check"] = "passed"

    result.update({
        "energy_E": E,
        "normalization": {
            "basis_matrix": basis,
            "basis_determinant": D,
            "columns": [[list(v), m] for v, m in normalized],
            "normalized_minor_gcd": normalized_gcd,
        },
        "parity_counts_order_00_10_01_11": parity,
        "odd_minor_pairs": odd,
        "even_nonzero_minor_pairs": even_nonzero,
        "bound_t": t,
        "bound_parity": parity_bound,
        "lower_bound": lower_bound,
        "gap_above_lower_bound": E - lower_bound,
        "defect_identity": {
            "left_E_minus_parity_bound": defect,
            "parity_deficit": parity_deficit,
            "three_times_parity_deficit": 3 * parity_deficit,
            "odd_square_surplus": odd_surplus,
            "even_square_surplus": even_surplus,
            "right_sum": certificate_defect,
        },
        "structure_checks": structure,
        "status": "all exact checks passed",
    })
    return result


class Receipt:
    """Deterministic aggregate with a checksum of every checked case."""

    def __init__(self, name):
        self.name = name
        self.counts = Counter()
        self.hash = sha256()

    def record(self, label, result):
        self.counts["cases"] += 1
        self.counts["rank_two" if result["rank"] == 2 else "rank_deficient"] += 1
        if result["rank"] == 2:
            self.counts["equality_E_equals_t"] += result["energy_E"] == result["t"]
            self.counts["equality_parity_bound"] += result["defect_identity"]["left_E_minus_parity_bound"] == 0
            self.counts["equality_combined_bound"] += result["gap_above_lower_bound"] == 0
        payload = json.dumps([label, result], sort_keys=True, separators=(",", ":"))
        self.hash.update(payload.encode("utf-8"))
        self.hash.update(b"\n")

    def finish(self):
        names = ["cases", "rank_two", "rank_deficient", "equality_E_equals_t",
                 "equality_parity_bound", "equality_combined_bound"]
        return {"name": self.name, **{k: self.counts[k] for k in names},
                "cases_sha256": self.hash.hexdigest()}


def transform_columns(columns, matrix, sign_pattern=0):
    """Apply an integer matrix; optional independent column sign changes."""
    output = []
    for i, ((x, y), m) in enumerate(columns):
        sign = -1 if (sign_pattern >> i) & 1 else 1
        output.append(((sign * (matrix[0][0] * x + matrix[0][1] * y),
                        sign * (matrix[1][0] * x + matrix[1][1] * y)), m))
    return output


def equality_family(m, k):
    assert m >= 1 and 0 <= k <= m
    return [((1, 0), m), ((0, 1), m), ((1, 1), k), ((1, -1), m - k)]


def run_finite_audit():
    """Run independent finite tests, returning a reproducible JSON certificate."""
    receipts = []
    witnesses = []
    equality_receipt = Receipt("exact equality families and integer transformations")
    matrices = [
        [[1, 0], [0, 1]],
        [[0, 1], [1, 0]],
        [[1, 3], [0, 1]],
        [[2, 1], [1, 1]],
        [[2, 1], [0, 3]],
        [[0, -2], [3, 1]],
    ]
    for m in range(1, 25):
        for k in range(m + 1):
            baseline = analyze_configuration(equality_family(m, k))
            expected_z = 3 * choose_two(m) - k * (m - k)
            expected_t = 3 * m * m + k * (m - k)
            expected_E = 3 * m * m + 4 * k * (m - k)
            assert (baseline["z"], baseline["t"], baseline["energy_E"]) == (expected_z, expected_t, expected_E)
            assert baseline["defect_identity"]["left_E_minus_parity_bound"] == 0
            for matrix_index, matrix in enumerate(matrices):
                det_matrix = abs(matrix[0][0] * matrix[1][1] - matrix[0][1] * matrix[1][0])
                for signs in (0, 5, 10, 15):
                    columns = transform_columns(equality_family(m, k), matrix, signs)
                    result = analyze_configuration(columns)
                    assert result["minor_gcd_D"] == det_matrix
                    assert (result["z"], result["t"], result["energy_E"]) == (expected_z, expected_t, expected_E)
                    assert result["defect_identity"]["left_E_minus_parity_bound"] == 0
                    equality_receipt.record([m, k, matrix_index, signs], result)
            if (m, k) in {(2, 0), (2, 1), (4, 1), (6, 3), (12, 3)}:
                witnesses.append(baseline)
    receipts.append(equality_receipt.finish())

    # Small exhaustive domain deliberately includes zero, opposite signs, and
    # nonprimitive vectors.  Repetition is represented by multiplicities.
    grid = [(x, y) for x in (-1, 0, 1) for y in (-1, 0, 1)] + [(2, 0), (0, 2)]
    exhaustive_receipt = Receipt("all multisets of size 1 through 7 from the stated 11-vector grid")
    exhaustive_by_n = []
    for n in range(1, 8):
        local = Receipt("n=" + str(n))
        for indices in combinations_with_replacement(range(len(grid)), n):
            columns = [(grid[index], multiplicity) for index, multiplicity in Counter(indices).items()]
            result = analyze_configuration(columns)
            local.record(indices, result)
            exhaustive_receipt.record(indices, result)
        exhaustive_by_n.append(local.finish())
    receipts.append(exhaustive_receipt.finish())

    seed = 20261128
    rng = random.Random(seed)
    random_receipt = Receipt("2000 seeded integer configurations and their transformed copies")
    for i in range(2000):
        columns = []
        for _ in range(rng.randrange(1, 15)):
            scale = rng.choice((1, 1, 2, 3))
            columns.append(((scale * rng.randrange(-9, 10), scale * rng.randrange(-9, 10)), rng.randrange(0, 8)))
        if i % 3 == 0:
            columns.append(((0, 0), 1 + i % 5))
        if i % 31 == 0:
            # Deliberate rank-one input exercises the documented skip path.
            columns = [((j, 2 * j), abs(j) + 1) for j in range(-3, 4)]
        baseline = analyze_configuration(columns)
        random_receipt.record([i, "original"], baseline)
        matrix = matrices[i % len(matrices)]
        result = analyze_configuration(transform_columns(columns, matrix, i % 16))
        random_receipt.record([i, "transformed"], result)
        assert result["rank"] == baseline["rank"]
        assert (result["n"], result["z"], result["t"], result["energy_E"]) == (baseline["n"], baseline["z"], baseline["t"], baseline["energy_E"])
        det_matrix = abs(matrix[0][0] * matrix[1][1] - matrix[0][1] * matrix[1][0])
        assert result["minor_gcd_D"] == det_matrix * baseline["minor_gcd_D"]
    receipts.append(random_receipt.finish())

    # A full-rank configuration whose column lattice is not obtained by merely
    # dividing every coordinate by the minor gcd.
    normalization_example = analyze_configuration([((4, 0), 2), ((1, 3), 1), ((5, 3), 3), ((-3, 3), 1)])
    assert normalization_example["minor_gcd_D"] == 12
    assert normalization_example["normalization"]["basis_matrix"] == [[4, 1], [0, 3]]

    return {
        "schema": SCHEMA,
        "status": "PASS",
        "scope": "Finite exact verification of identities, bounds, normalizations, and witnesses; not a proof of the universal theorem.",
        "arithmetic": "Python arbitrary-precision integers only",
        "identities_checked": [
            "z+t=n(n-1)/2",
            "det(A A^T)=sum_{i<j} det(A_i,A_j)^2 with multiplicities",
            "D=det(actual column-lattice basis)",
            "normalized columns are integral and have gcd of minors 1",
            "odd minor count = r10*r01+r10*r11+r01*r11",
            "E-(4t-3floor(n^2/3))=3(floor(n^2/3)-odd)+odd_square_surplus+even_square_surplus",
            "E>=max(t,4t-3floor(n^2/3))",
            "E-t=3*even_nonzero_count+odd_square_surplus+even_square_surplus",
            "integer nonsingular row transforms and column sign changes preserve normalized E,z,t",
        ],
        "finite_structure_checks": [
            "E=t implies at most three nonzero projective directions in every tested configuration",
            "zero parity defect implies balanced nonzero parity classes and a four-direction normal form in every tested configuration",
        ],
        "receipts": receipts,
        "exhaustive_grid": [list(v) for v in grid],
        "exhaustive_by_n": exhaustive_by_n,
        "random_seed": seed,
        "transformation_matrices": matrices,
        "equality_family_witnesses": witnesses,
        "nontrivial_lattice_normalization_example": normalization_example,
        "total_checked_cases": sum(r["cases"] for r in receipts),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--input", type=Path, help="Check one compressed configuration from JSON.")
    parser.add_argument("--output", type=Path, help="Write the exact JSON result here; otherwise print it.")
    args = parser.parse_args()
    if args.input:
        result = analyze_configuration(json.loads(args.input.read_text(encoding="utf-8")))
    else:
        result = run_finite_audit()
    encoded = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if args.output:
        args.output.write_text(encoded, encoding="utf-8")
        if args.input:
            print(json.dumps({"status": result["status"], "output": str(args.output)}, sort_keys=True))
        else:
            print(json.dumps({"status": result["status"], "total_checked_cases": result["total_checked_cases"],
                              "output": str(args.output)}, sort_keys=True))
    else:
        print(encoded, end="")


if __name__ == "__main__":
    main()

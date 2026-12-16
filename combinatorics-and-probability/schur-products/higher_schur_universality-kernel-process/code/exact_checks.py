#!/usr/bin/env python3
"""Exact finite checks accompanying the higher Schur-power universality paper.

Only Python's standard library is used. All probability calculations use integers
and fractions.Fraction; decimal strings are produced by integer long division.
These checks validate finite identities and examples. They do not establish the
asymptotic universality theorem or its imported analytic-rank theorem.

Run from any directory:
    python3 exact_checks.py --output-dir ../evidence

The structured examples use two-variable Veronese maps and binary cubic Schur
quotients. Every evaluation row is represented by its canonical row space, and an
exact dynamic program adds independent sample points. Row-space total variation
equals kernel-space total variation because
orthogonal complementation is a bijection. The iid comparison assigns the same
probability to every subspace of a given dimension. Unattained subspaces are
included in the total-variation calculation, without having to enumerate them.
"""

from __future__ import annotations

import argparse
import itertools
import json
import math
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from pathlib import Path


@lru_cache(maxsize=None)
def gaussian_binomial(n: int, s: int, q: int) -> int:
    """Number of s-dimensional subspaces of F_q^n, with the zero convention."""
    if s < 0 or s > n:
        return 0
    s = min(s, n - s)
    numerator = denominator = 1
    for i in range(s):
        numerator *= q ** (n - i) - 1
        denominator *= q ** (s - i) - 1
    quotient, remainder = divmod(numerator, denominator)
    assert remainder == 0
    return quotient


@lru_cache(maxsize=None)
def iid_rank_probabilities(m: int, n: int, q: int) -> tuple[Fraction, ...]:
    """Exact rank distribution of a uniform m by n matrix over F_q."""
    answer = []
    for rank in range(min(m, n) + 1):
        count = Fraction(1)
        for i in range(rank):
            count *= Fraction(
                (q**m - q**i) * (q**n - q**i), q**rank - q**i
            )
        assert count.denominator == 1
        answer.append(count / q ** (m * n))
    assert sum(answer, Fraction(0)) == 1
    return tuple(answer)


def decimal_string(value: Fraction, digits: int = 12) -> str:
    """Truncated decimal, without a floating-point conversion."""
    sign = "-" if value < 0 else ""
    value = abs(value)
    scaled = value.numerator * 10**digits // value.denominator
    whole, fractional = divmod(scaled, 10**digits)
    return f"{sign}{whole}.{fractional:0{digits}d}"


def rational_record(value: Fraction | int) -> dict[str, str]:
    value = Fraction(value)
    return {
        "exact": str(value),
        "decimal_truncated_12_places": decimal_string(value),
    }


def check_gaussian_partial_sums() -> dict[str, object]:
    """Check the signed inversion identity used to recover subspace laws."""
    checked = 0
    for q in (2, 3, 5, 7):
        for m in range(13):
            for cutoff in range(m + 3):
                left = sum(
                    (-1) ** j
                    * q ** (j * (j - 1) // 2)
                    * gaussian_binomial(m, j, q)
                    for j in range(cutoff + 1)
                )
                if m == 0:
                    right = 1
                else:
                    right = (
                        (-1) ** cutoff
                        * q ** (cutoff * (cutoff + 1) // 2)
                        * gaussian_binomial(m - 1, cutoff, q)
                    )
                assert left == right, (q, m, cutoff, left, right)
                checked += 1
    return {"passed": True, "identities_checked": checked, "max_dimension": 12}


def check_iid_moments() -> dict[str, object]:
    """Compare exact rank counts with Gaussian moments of the right kernel."""
    normalizations = moments = 0
    for q in (2, 3, 5, 7):
        for m in range(7):
            for n in range(7):
                law = iid_rank_probabilities(m, n, q)
                assert sum(law, Fraction(0)) == 1
                normalizations += 1
                for s in range(n + 1):
                    actual = sum(
                        probability * gaussian_binomial(n - rank, s, q)
                        for rank, probability in enumerate(law)
                    )
                    expected = Fraction(gaussian_binomial(n, s, q), q ** (m * s))
                    assert actual == expected, (q, m, n, s, actual, expected)
                    moments += 1
    return {
        "passed": True,
        "rank_law_normalizations": normalizations,
        "gaussian_moments_checked": moments,
        "max_rows": 6,
        "max_columns": 6,
    }


def binary_rank(rows: tuple[int, ...]) -> int:
    """Independent XOR elimination for the exhaustive binary-matrix check."""
    basis: dict[int, int] = {}
    for row in rows:
        while row:
            pivot = row.bit_length() - 1
            if pivot in basis:
                row ^= basis[pivot]
            else:
                basis[pivot] = row
                break
    return len(basis)


def check_binary_enumeration() -> dict[str, object]:
    matrices = 0
    sizes = 0
    largest_counts = None
    for m in range(4):
        for n in range(4):
            counts = Counter(
                binary_rank(rows)
                for rows in itertools.product(range(2**n), repeat=m)
            )
            total = 2 ** (m * n)
            assert sum(counts.values()) == total
            law = iid_rank_probabilities(m, n, 2)
            for rank, probability in enumerate(law):
                assert Fraction(counts[rank], total) == probability
            matrices += total
            sizes += 1
            if (m, n) == (3, 3):
                largest_counts = {str(rank): counts[rank] for rank in range(4)}
    return {
        "passed": True,
        "matrix_sizes": sizes,
        "matrices_enumerated": matrices,
        "rank_counts_for_binary_3_by_3": largest_counts,
    }


Row = tuple[int, ...]
Space = tuple[Row, ...]


def pivot(row: Row) -> int:
    return next(i for i, value in enumerate(row) if value)


@lru_cache(maxsize=None)
def add_row(space: Space, row: Row, q: int) -> Space:
    """Add one row to a canonical RREF basis, for the prime fields used here."""
    v = list(row)
    for old in space:
        coefficient = v[pivot(old)]
        if coefficient:
            v = [(x - coefficient * y) % q for x, y in zip(v, old)]
    if not any(v):
        return space
    new_pivot = next(i for i, value in enumerate(v) if value)
    inverse = pow(v[new_pivot], q - 2, q)
    v = [(inverse * x) % q for x in v]
    rows = []
    for old in space:
        coefficient = old[new_pivot]
        rows.append(tuple((x - coefficient * y) % q for x, y in zip(old, v)))
    rows.append(tuple(v))
    rows.sort(key=pivot)
    return tuple(rows)


def assert_rref(space: Space, q: int, dimension: int) -> None:
    pivots = [pivot(row) for row in space]
    assert pivots == sorted(set(pivots))
    for i, row in enumerate(space):
        assert len(row) == dimension and all(0 <= x < q for x in row)
        assert row[pivots[i]] == 1
        for j, p in enumerate(pivots):
            assert row[p] == (1 if i == j else 0)


def veronese_row(x: int, y: int, degree: int, q: int) -> Row:
    return tuple(
        (pow(x, degree - j, q) * pow(y, j, q)) % q for j in range(degree + 1)
    )


def occupancy_rank_counts(q: int, degree: int, samples: int) -> dict[int, int]:
    """Independent count for a rational normal curve on P^1(F_q).

    There are q+1 projective points, each with q-1 nonzero vector representatives,
    and one zero vector. Any degree+1 distinct evaluation directions are linearly
    independent. For ranks below degree+1, inclusion-exclusion counts sample
    sequences that use exactly that many nonzero directions.
    """
    dimension = degree + 1
    directions = q + 1
    answer = {}
    for rank in range(dimension):
        answer[rank] = math.comb(directions, rank) * sum(
            (-1) ** (rank - j)
            * math.comb(rank, j)
            * (1 + (q - 1) * j) ** samples
            for j in range(rank + 1)
        )
        assert answer[rank] >= 0
    answer[dimension] = q ** (2 * samples) - sum(answer.values())
    assert answer[dimension] >= 0
    return answer


def check_veronese(q: int, degree: int, max_samples: int = 8) -> dict[str, object]:
    dimension = degree + 1
    evaluations = [
        veronese_row(x, y, degree, q)
        for x, y in itertools.product(range(q), repeat=2)
    ]
    # A row and any nonzero scalar multiple give the same transition on spaces.
    direction_counts: Counter[Space] = Counter(add_row((), row, q) for row in evaluations)
    assert direction_counts[()] == 1
    assert len(direction_counts) == q + 2
    assert all(count == q - 1 for space, count in direction_counts.items() if space)

    # Check the Vandermonde independence used by the separate occupancy count.
    directions = [space[0] for space in direction_counts if space]
    for selected in itertools.combinations(directions, dimension):
        space: Space = ()
        for row in selected:
            space = add_row(space, row, q)
        assert len(space) == dimension

    # Independent first-moment oracle: count zeros of every coefficient vector.
    polynomial_zero_counts = []
    for coefficients in itertools.product(range(q), repeat=dimension):
        polynomial_zero_counts.append(
            sum(
                sum(a * b for a, b in zip(coefficients, row)) % q == 0
                for row in evaluations
            )
        )

    counts: dict[Space, int] = {(): 1}
    records = []
    for samples in range(max_samples + 1):
        denominator = q ** (2 * samples)
        assert sum(counts.values()) == denominator
        structured_rank_counts: Counter[int] = Counter()
        spaces_by_rank: Counter[int] = Counter()
        for space, count in counts.items():
            assert count > 0
            assert_rref(space, q, dimension)
            structured_rank_counts[len(space)] += count
            spaces_by_rank[len(space)] += 1

        occupancy_counts = occupancy_rank_counts(q, degree, samples)
        assert all(
            structured_rank_counts[rank] == occupancy_counts[rank]
            for rank in range(dimension + 1)
        )

        expected_kernel_size = sum(
            Fraction(count * q ** (dimension - len(space)), denominator)
            for space, count in counts.items()
        )
        zero_count_oracle = sum(
            Fraction(zero_count**samples, denominator)
            for zero_count in polynomial_zero_counts
        )
        assert expected_kernel_size == zero_count_oracle

        iid_rank = iid_rank_probabilities(samples, dimension, q)
        iid_probability_by_rank = {
            rank: (
                iid_rank[rank] / gaussian_binomial(dimension, rank, q)
                if rank < len(iid_rank)
                else Fraction(0)
            )
            for rank in range(dimension + 1)
        }
        supported_l1 = sum(
            abs(Fraction(count, denominator) - iid_probability_by_rank[len(space)])
            for space, count in counts.items()
        )
        missing_iid_mass = sum(
            (gaussian_binomial(dimension, rank, q) - spaces_by_rank[rank])
            * iid_probability_by_rank[rank]
            for rank in range(dimension + 1)
        )
        full_tv = (supported_l1 + missing_iid_mass) / 2
        rank_tv = sum(
            abs(
                Fraction(structured_rank_counts[rank], denominator)
                - (iid_rank[rank] if rank < len(iid_rank) else Fraction(0))
            )
            for rank in range(dimension + 1)
        ) / 2
        assert 0 <= rank_tv <= full_tv <= 1
        max_rank = min(samples, dimension)
        records.append(
            {
                "samples": samples,
                "reachable_rowspaces": len(counts),
                "structured_rank_probabilities": {
                    str(rank): str(Fraction(structured_rank_counts[rank], denominator))
                    for rank in range(dimension + 1)
                },
                "iid_rank_probabilities": {
                    str(rank): str(iid_rank[rank] if rank < len(iid_rank) else Fraction(0))
                    for rank in range(dimension + 1)
                },
                "structured_maximal_rank_probability": rational_record(
                    Fraction(structured_rank_counts[max_rank], denominator)
                ),
                "iid_maximal_rank_probability": rational_record(iid_rank[max_rank]),
                "rowspace_and_kernel_total_variation": rational_record(full_tv),
                "rank_total_variation": rational_record(rank_tv),
                "iid_mass_on_unattained_rowspaces": rational_record(missing_iid_mass),
                "expected_kernel_cardinality": str(expected_kernel_size),
                "independent_occupancy_check": "passed",
                "independent_zero_count_moment_check": "passed",
            }
        )
        if samples < max_samples:
            next_counts: defaultdict[Space, int] = defaultdict(int)
            for space, count in counts.items():
                for direction, multiplicity in direction_counts.items():
                    new_space = add_row(space, direction[0], q) if direction else space
                    next_counts[new_space] += count * multiplicity
            counts = dict(next_counts)

    return {
        "passed": True,
        "field_order": q,
        "degree": degree,
        "variables": 2,
        "coefficient_dimension": dimension,
        "sample_points": "independent uniform points of F_q^2, including zero",
        "monomial_order": [f"X^{degree-j} Y^{j}" for j in range(degree + 1)],
        "all_coefficient_vectors_checked_for_zero_moment": q**dimension,
        "all_subspaces_count": sum(gaussian_binomial(dimension, rank, q) for rank in range(dimension + 1)),
        "examples": records,
    }


def homogeneous_exponents(variables: int, degree: int) -> list[tuple[int, ...]]:
    """Enumerate exponent vectors of monomials of exactly the stated degree."""
    return [
        powers
        for powers in itertools.product(range(degree + 1), repeat=variables)
        if sum(powers) == degree
    ]


def reduce_exponents(powers: tuple[int, ...], q: int) -> tuple[int, ...]:
    """Apply X^q=X; a positive exponent never reduces to zero."""
    return tuple(0 if power == 0 else 1 + (power - 1) % (q - 1) for power in powers)


def check_schur_quotient_dimensions() -> dict[str, object]:
    """Check the finite-field correction to the symmetric-power dimension.

    Direct reduction of every homogeneous monomial is compared with the stated
    coefficient formula for chi_q(k,d). This catches, for example, the erroneous
    use of binomial(k+d-1,d) for binary cubic Schur powers.
    """
    checked = 0
    for q in (2, 3, 5):
        for variables in range(1, 6):
            for degree in range(1, 7):
                actual = {
                    reduce_exponents(powers, q)
                    for powers in homogeneous_exponents(variables, degree)
                }
                expected = {
                    powers
                    for powers in itertools.product(range(q), repeat=variables)
                    if 1 <= sum(powers) <= degree
                    and (sum(powers) - degree) % (q - 1) == 0
                }
                assert actual == expected, (q, variables, degree)
                checked += 1
    return {
        "passed": True,
        "dimensions_and_reduced_monomial_sets_checked": checked,
        "field_orders": [2, 3, 5],
        "max_variables": 5,
        "max_degree": 6,
        "binary_cubic_dimension_formula": "k + binomial(k,2) + binomial(k,3)",
    }


def check_binary_cubic(variables: int, max_samples: int = 10) -> dict[str, object]:
    """Exact DP for the binary cubic Schur quotient in two or three variables.

    After reducing X_i^2=X_i, the basis consists of every nonempty squarefree
    monomial. Thus the 2^k-1 nonzero evaluation rows are independent when k<=3.
    This gives a separate occupancy oracle and at most 2^(2^k-1) rowspaces.
    These intentionally tiny examples have substantial finite-size effects.
    """
    assert variables in (2, 3)
    q, degree = 2, 3
    unreduced = homogeneous_exponents(variables, degree)
    monomials = sorted({reduce_exponents(powers, q) for powers in unreduced})
    dimension = len(monomials)
    assert dimension == sum(math.comb(variables, j) for j in range(1, variables + 1))
    assert dimension == 2**variables - 1
    evaluations = [
        tuple(math.prod(pow(x, power, q) for x, power in zip(point, powers)) % q
              for powers in monomials)
        for point in itertools.product(range(q), repeat=variables)
    ]
    zero = (0,) * dimension
    assert evaluations.count(zero) == 1
    nonzero_evaluations = [row for row in evaluations if row != zero]
    span: Space = ()
    for row in nonzero_evaluations:
        span = add_row(span, row, q)
    assert len(span) == dimension

    polynomial_zero_counts = [
        sum(sum(a * b for a, b in zip(coefficients, row)) % q == 0
            for row in evaluations)
        for coefficients in itertools.product(range(q), repeat=dimension)
    ]
    point_count = q**variables
    counts: dict[Space, int] = {(): 1}
    records = []
    for samples in range(max_samples + 1):
        denominator = point_count**samples
        assert sum(counts.values()) == denominator
        ranks: Counter[int] = Counter()
        spaces_by_rank: Counter[int] = Counter()
        for space, count in counts.items():
            assert count > 0
            assert_rref(space, q, dimension)
            ranks[len(space)] += count
            spaces_by_rank[len(space)] += 1
        # Choose the r used nonzero points, then require each to occur at least
        # once. The zero point can occur any number of times.
        occupancy = {
            rank: math.comb(dimension, rank)
            * sum((-1) ** (rank - j) * math.comb(rank, j) * (1 + j) ** samples
                  for j in range(rank + 1))
            for rank in range(dimension + 1)
        }
        assert all(ranks[rank] == occupancy[rank] for rank in range(dimension + 1))
        expected_kernel_size = sum(
            Fraction(count * q ** (dimension - len(space)), denominator)
            for space, count in counts.items()
        )
        assert expected_kernel_size == sum(
            Fraction(zero_count**samples, denominator)
            for zero_count in polynomial_zero_counts
        )
        iid_rank = iid_rank_probabilities(samples, dimension, q)
        iid_probability_by_rank = [
            (iid_rank[rank] / gaussian_binomial(dimension, rank, q)
             if rank < len(iid_rank) else Fraction(0))
            for rank in range(dimension + 1)
        ]
        supported_l1 = sum(
            abs(Fraction(count, denominator) - iid_probability_by_rank[len(space)])
            for space, count in counts.items()
        )
        missing_iid_mass = sum(
            (gaussian_binomial(dimension, rank, q) - spaces_by_rank[rank])
            * iid_probability_by_rank[rank]
            for rank in range(dimension + 1)
        )
        full_tv = (supported_l1 + missing_iid_mass) / 2
        rank_tv = sum(
            abs(Fraction(ranks[rank], denominator)
                - (iid_rank[rank] if rank < len(iid_rank) else Fraction(0)))
            for rank in range(dimension + 1)
        ) / 2
        assert 0 <= rank_tv <= full_tv <= 1
        max_rank = min(samples, dimension)
        records.append({
            "samples": samples,
            "reachable_rowspaces": len(counts),
            "structured_rank_probabilities": {
                str(rank): str(Fraction(ranks[rank], denominator))
                for rank in range(dimension + 1)
            },
            "iid_rank_probabilities": {
                str(rank): str(iid_rank[rank] if rank < len(iid_rank) else Fraction(0))
                for rank in range(dimension + 1)
            },
            "structured_maximal_rank_probability": rational_record(
                Fraction(ranks[max_rank], denominator)),
            "iid_maximal_rank_probability": rational_record(iid_rank[max_rank]),
            "rowspace_and_kernel_total_variation": rational_record(full_tv),
            "rank_total_variation": rational_record(rank_tv),
            "iid_mass_on_unattained_rowspaces": rational_record(missing_iid_mass),
            "expected_kernel_cardinality": str(expected_kernel_size),
            "independent_occupancy_check": "passed",
            "independent_zero_count_moment_check": "passed",
        })
        if samples < max_samples:
            next_counts: defaultdict[Space, int] = defaultdict(int)
            for space, count in counts.items():
                for row in evaluations:
                    next_counts[add_row(space, row, q)] += count
            counts = dict(next_counts)
    return {
        "passed": True,
        "field_order": q,
        "degree": degree,
        "variables": variables,
        "unreduced_symmetric_power_dimension": len(unreduced),
        "coefficient_dimension": dimension,
        "sample_points": "independent uniform points of F_2^k, including zero",
        "reduced_monomial_exponent_vectors": [list(powers) for powers in monomials],
        "all_coefficient_vectors_checked_for_zero_moment": q**dimension,
        "all_subspaces_count": sum(gaussian_binomial(dimension, rank, q)
                                   for rank in range(dimension + 1)),
        "examples": records,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path(__file__).resolve().parents[1] / "evidence",
        help="Directory for the deterministic exact_checks.json evidence file.",
    )
    args = parser.parse_args()
    result = {
        "status": "all checks passed",
        "arithmetic": "exact integers and fractions.Fraction; no floating-point calculations",
        "scope": "Finite identity and model checks only; not a proof of asymptotic convergence.",
        "gaussian_inversion": check_gaussian_partial_sums(),
        "iid_rank_and_moments": check_iid_moments(),
        "binary_exhaustion": check_binary_enumeration(),
        "veronese_models": [check_veronese(5, 3), check_veronese(3, 2)],
        "schur_quotient_dimensions": check_schur_quotient_dimensions(),
        "binary_cubic_schur_models": [check_binary_cubic(2), check_binary_cubic(3)],
    }
    args.output_dir.mkdir(parents=True, exist_ok=True)
    output = args.output_dir / "exact_checks.json"
    output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(result["status"])
    print(f"Gaussian inversion identities: {result['gaussian_inversion']['identities_checked']}")
    print(f"Exact iid Gaussian moments: {result['iid_rank_and_moments']['gaussian_moments_checked']}")
    print(f"Binary matrices enumerated: {result['binary_exhaustion']['matrices_enumerated']}")
    print(f"Schur quotient dimensions: {result['schur_quotient_dimensions']['dimensions_and_reduced_monomial_sets_checked']}")
    for model in result["veronese_models"] + result["binary_cubic_schur_models"]:
        threshold = model["examples"][model["coefficient_dimension"]]
        probability = threshold["structured_maximal_rank_probability"]
        print(
            f"q={model['field_order']}, d={model['degree']}, k={model['variables']}, "
            f"N=D={model['coefficient_dimension']}: "
            f"P(full rank)={probability['exact']} "
            f"({probability['decimal_truncated_12_places']})"
        )
    print(f"Evidence: {output.resolve()}")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Exact finite checks for noisy recovery of alternating forms.

This is a reproducible arithmetic verification program, not a proof assistant.
It uses only the Python standard library. All checks use exact integers and
fractions, including the Bhattacharyya checks (noise square roots are rational).
GF(4) is represented as GF(2)[x]/(x^2+x+1), with elements 0,1,x,x+1.
"""
from __future__ import annotations
import argparse
from collections import Counter
from fractions import Fraction
from itertools import product
import json
from pathlib import Path
import time


class Field:
    def __init__(self, q: int):
        if q not in (2, 3, 4):
            raise ValueError("This verifier implements only GF(2), GF(3), GF(4).")
        self.q = q
        self.elements = tuple(range(q))
        self.add_table = [[self._add(a, b) for b in self.elements] for a in self.elements]
        self.mul_table = [[self._mul(a, b) for b in self.elements] for a in self.elements]
        self.neg_table = [next(b for b in self.elements if self.add_table[a][b] == 0)
                          for a in self.elements]
        self.inv_table = [None] + [next(b for b in self.elements
                                       if self.mul_table[a][b] == 1)
                                  for a in self.elements[1:]]

    def _add(self, a: int, b: int) -> int:
        return (a ^ b) if self.q == 4 else (a + b) % self.q

    def _mul(self, a: int, b: int) -> int:
        if self.q != 4:
            return a * b % self.q
        value = 0
        while b:
            if b & 1:
                value ^= a
            b >>= 1
            a <<= 1
            if a & 4:
                a ^= 7  # x^2+x+1
        return value

    def add(self, a: int, b: int) -> int:
        return self.add_table[a][b]

    def mul(self, a: int, b: int) -> int:
        return self.mul_table[a][b]

    def sub(self, a: int, b: int) -> int:
        return self.add_table[a][self.neg_table[b]]

    def dot(self, a, b) -> int:
        out = 0
        for x, y in zip(a, b):
            out = self.add_table[out][self.mul_table[x][y]]
        return out

    def matvec(self, matrix, vector):
        return tuple(self.dot(row, vector) for row in matrix)

    def rank(self, matrix) -> int:
        rows = [list(row) for row in matrix]
        height = len(rows)
        width = len(rows[0]) if rows else 0
        pivot_row = 0
        for col in range(width):
            pivot = next((i for i in range(pivot_row, height) if rows[i][col]), None)
            if pivot is None:
                continue
            rows[pivot_row], rows[pivot] = rows[pivot], rows[pivot_row]
            inv = self.inv_table[rows[pivot_row][col]]
            rows[pivot_row] = [self.mul(x, inv) for x in rows[pivot_row]]
            for i in range(height):
                if i == pivot_row:
                    continue
                coeff = rows[i][col]
                if coeff:
                    rows[i] = [self.sub(a, self.mul(coeff, b))
                               for a, b in zip(rows[i], rows[pivot_row])]
            pivot_row += 1
            if pivot_row == height:
                break
        return pivot_row


def check_field(field: Field) -> int:
    q = field.q
    checks = 0
    for a, b, c in product(range(q), repeat=3):
        assert field.add(field.add(a, b), c) == field.add(a, field.add(b, c))
        assert field.mul(field.mul(a, b), c) == field.mul(a, field.mul(b, c))
        assert field.mul(a, field.add(b, c)) == field.add(field.mul(a, b), field.mul(a, c))
        checks += 3
    for a, b in product(range(q), repeat=2):
        assert field.add(a, b) == field.add(b, a)
        assert field.mul(a, b) == field.mul(b, a)
        checks += 2
    for a in range(q):
        assert field.add(a, field.neg_table[a]) == 0
        assert field.mul(a, 1) == a
        if a:
            assert field.mul(a, field.inv_table[a]) == 1
        checks += 2 + bool(a)
    return checks


def alternating_matrix(field: Field, n: int, coefficients):
    matrix = [[0] * n for _ in range(n)]
    k = 0
    for i in range(n):
        for j in range(i + 1, n):
            matrix[i][j] = coefficients[k]
            matrix[j][i] = field.neg_table[coefficients[k]]
            k += 1
    return tuple(tuple(row) for row in matrix)


def alternating_matrices(field: Field, n: int):
    for coefficients in product(range(field.q), repeat=n * (n - 1) // 2):
        yield alternating_matrix(field, n, coefficients)


def canonical_alternating(field: Field, n: int, rank: int):
    assert rank % 2 == 0 and 0 <= rank <= n
    matrix = [[0] * n for _ in range(n)]
    for i in range(0, rank, 2):
        matrix[i][i + 1] = 1
        matrix[i + 1][i] = field.neg_table[1]
    return tuple(tuple(row) for row in matrix)


def gaussian_binomial(n: int, r: int, q: int) -> int:
    if r < 0 or r > n:
        return 0
    value = Fraction(1)
    for j in range(r):
        value *= Fraction(q ** (n - j) - 1, q ** (r - j) - 1)
    assert value.denominator == 1
    return value.numerator


def alternating_rank_count(n: int, rank: int, q: int) -> int:
    if rank % 2 or rank < 0 or rank > n:
        return 0
    s = rank // 2
    value = gaussian_binomial(n, rank, q) * q ** (s * (s - 1))
    for j in range(1, s + 1):
        value *= q ** (2 * j - 1) - 1
    return value


def pairing_counts(field: Field, matrix):
    n = len(matrix)
    vectors = tuple(product(range(field.q), repeat=n))
    counts = Counter()
    for v in vectors:
        image = field.matvec(matrix, v)
        for u in vectors:
            counts[field.dot(u, image)] += 1
    return counts


def expected_pairing_counts(n: int, rank: int, q: int):
    total = q ** (2 * n)
    law = {a: Fraction(1 - Fraction(1, q ** rank), q)
           for a in range(q)}
    law[0] += Fraction(1, q ** rank)
    out = {}
    for a, probability in law.items():
        value = probability * total
        assert value.denominator == 1
        out[a] = value.numerator
    return out


def exhaustive_pairings(field: Field, n: int):
    checked = 0
    hist = Counter()
    for matrix in alternating_matrices(field, n):
        rank = field.rank(matrix)
        assert rank % 2 == 0, "An alternating matrix has even rank."
        hist[rank] += 1
        actual = pairing_counts(field, matrix)
        expected = expected_pairing_counts(n, rank, field.q)
        assert all(actual[a] == expected[a] for a in range(field.q)), (
            field.q, n, matrix, actual, expected)
        checked += 1
    assert checked == field.q ** (n * (n - 1) // 2)
    assert all(hist[r] == alternating_rank_count(n, r, field.q)
               for r in range(n + 1))
    return {
        "q": field.q, "n": n,
        "matrices_checked": checked,
        "vector_pairs_per_matrix": field.q ** (2 * n),
        "rank_counts": dict(sorted(hist.items())),
        "result": "PASS",
    }


def exhaustive_rank_counts(field: Field, n: int):
    hist = Counter(field.rank(matrix) for matrix in alternating_matrices(field, n))
    for r in range(n + 1):
        assert hist[r] == alternating_rank_count(n, r, field.q)
    assert sum(hist.values()) == field.q ** (n * (n - 1) // 2)
    representative_checks = []
    for rank in range(0, n + 1, 2):
        matrix = canonical_alternating(field, n, rank)
        actual = pairing_counts(field, matrix)
        expected = expected_pairing_counts(n, rank, field.q)
        assert all(actual[a] == expected[a] for a in range(field.q))
        representative_checks.append(rank)
    return {
        "q": field.q, "n": n,
        "matrices_counted": sum(hist.values()),
        "rank_counts": dict(sorted(hist.items())),
        "canonical_ranks_with_exhaustive_pairing_check": representative_checks,
        "result": "PASS",
    }


def noise_roots(q: int):
    """Return rational square roots of several probability distributions."""
    if q == 2:
        return [
            ("full_support", (Fraction(4, 5), Fraction(3, 5))),
            ("point_mass", (Fraction(1), Fraction(0))),
        ]
    if q == 3:
        return [
            ("full_support", (Fraction(1, 3), Fraction(2, 3), Fraction(2, 3))),
            ("one_zero_mass", (Fraction(0), Fraction(3, 5), Fraction(4, 5))),
        ]
    return [
        ("full_support", (Fraction(1, 5), Fraction(2, 5), Fraction(2, 5), Fraction(4, 5))),
        ("two_zero_masses", (Fraction(0), Fraction(0), Fraction(3, 5), Fraction(4, 5))),
    ]


def product_probability(probabilities, word):
    value = Fraction(1)
    for a in word:
        value *= probabilities[a]
    return value


def bhattacharyya_checks(field: Field, rank: int, roots):
    q = field.q
    probabilities = tuple(x * x for x in roots)
    assert sum(probabilities) == 1
    beta = sum(roots) ** 2 / q
    assert beta < 1
    b = [sum(roots[e] * roots[field.sub(e, a)] for e in range(q))
         for a in range(q)]
    assert b[0] == 1
    assert sum(b) / q == beta
    # Entrywise Gram identity proves the autocorrelation matrix is positive semidefinite.
    for x, y in product(range(q), repeat=2):
        gram_entry = sum(roots[field.sub(e, x)] * roots[field.sub(e, y)] for e in range(q))
        assert gram_entry == b[field.sub(y, x)]
    atom = Fraction(1, q ** rank)
    shift_law = [(1 - atom) / q for _ in range(q)]
    shift_law[0] += atom
    moment = sum(shift_law[a] * b[a] for a in range(q))
    exact = atom + (1 - atom) * beta
    assert moment == exact

    # Direct expectation of square-root likelihood ratios, with zero masses excluded.
    direct = Fraction(0)
    for e, a in product(range(q), repeat=2):
        if roots[e]:
            direct += probabilities[e] * shift_law[a] * roots[field.sub(e, a)] / roots[e]
    assert direct == exact

    # Direct pairwise likelihood probability for two observations.
    likelihood_probability = Fraction(0)
    for e1, e2, a1, a2 in product(range(q), repeat=4):
        probability = probabilities[e1] * probabilities[e2] * shift_law[a1] * shift_law[a2]
        if not probability:
            continue
        old = probabilities[e1] * probabilities[e2]
        new = probabilities[field.sub(e1, a1)] * probabilities[field.sub(e2, a2)]
        if new >= old:
            likelihood_probability += probability
    assert likelihood_probability <= exact ** 2
    return {
        "rank": rank,
        "probabilities": [str(p) for p in probabilities],
        "beta": str(beta),
        "one_sample_sqrt_likelihood_moment": str(moment),
        "two_sample_pairwise_error_event_probability": str(likelihood_probability),
        "two_sample_bhattacharyya_upper_bound": str(exact ** 2),
        "result": "PASS",
    }


def likelihood_volume_checks(field: Field, roots, length: int = 3):
    probabilities = tuple(x * x for x in roots)
    words = tuple(product(range(field.q), repeat=length))
    masses = {word: product_probability(probabilities, word) for word in words}
    checked = 0
    for e in words:
        pe = masses[e]
        if pe == 0:
            continue
        accepted = 0
        for shift in words:
            candidate = tuple(field.sub(x, a) for x, a in zip(e, shift))
            accepted += masses[candidate] >= pe
        assert accepted * pe <= 1
        # Exact change-of-measure formula used in the third-order proof:
        # Uniform shift acceptance = E_pi[q^(-I(Z)) 1(I(Z)>=I(e))].
        # Since q^I(z)=q^length*pi(z), the summands cancel exactly.
        uniform_probability = Fraction(accepted, field.q ** length)
        changed_measure = sum(
            (mass / (field.q ** length * mass))
            for mass in masses.values() if mass >= pe
        )
        assert uniform_probability == changed_measure
        checked += 1
    return {"length": length, "positive_mass_words_checked": checked, "result": "PASS"}


def exact_small_ml(field: Field, roots, length: int = 3):
    """Average ML success for n=2, D=1, all possible scalar designs and outputs."""
    q = field.q
    probabilities = tuple(x * x for x in roots)
    words = tuple(product(range(q), repeat=length))
    atom = Fraction(1, q ** 2)
    design_law = [(1 - atom) / q for _ in range(q)]
    design_law[0] += atom
    average_success = Fraction(0)
    best_design_success = Fraction(0)
    successes = []
    for design in words:
        design_probability = product_probability(design_law, design)
        conditional_success = Fraction(0)
        for y in words:
            likelihoods = []
            for h in range(q):
                residual = tuple(field.sub(yi, field.mul(ai, h))
                                 for yi, ai in zip(y, design))
                likelihoods.append(product_probability(probabilities, residual))
            conditional_success += max(likelihoods) / q
        best_design_success = max(best_design_success, conditional_success)
        average_success += design_probability * conditional_success
        successes.append(conditional_success)

    # Integer gamma makes the finite information-spectrum bounds exactly rational.
    checked_bounds = []
    for gamma in (1, 2):
        # S <= N-D+gamma is equivalent to pi(e) >= q^(-(N-D+gamma)).
        converse_threshold = Fraction(1, q ** (length - 1 + gamma))
        converse_cdf = sum(product_probability(probabilities, e) for e in words
                           if product_probability(probabilities, e) >= converse_threshold)
        converse = converse_cdf + Fraction(1, q ** gamma)
        assert all(success <= converse for success in successes)
        for cutoff in (2, 3):
            # S > N-D-gamma, with real exponents unnecessary for these cases.
            exponent = length - 1 - gamma
            ach_threshold = Fraction(1, q ** exponent) if exponent >= 0 else Fraction(q ** (-exponent))
            bad_noise = sum(product_probability(probabilities, e) for e in words
                            if 0 < product_probability(probabilities, e) < ach_threshold)
            high_density = (1 + Fraction(q - 1, q ** cutoff)) ** length
            beta = sum(roots) ** 2 / q
            low_error = Fraction(0)
            if cutoff > 2:
                rho2 = Fraction(1, q ** 2) + (1 - Fraction(1, q ** 2)) * beta
                low_error = (q - 1) * rho2 ** length
            error_upper = bad_noise + high_density * Fraction(1, q ** gamma) + low_error
            assert 1 - average_success <= error_upper
            checked_bounds.append({
                "gamma": gamma, "rank_cutoff": cutoff,
                "error_upper": str(error_upper),
                "success_converse": str(converse),
            })
    return {
        "n": 2, "dimension": 1, "samples": length,
        "designs_enumerated": q ** length,
        "outputs_per_design": q ** length,
        "source_forms": q,
        "average_ml_success": str(average_success),
        "best_design_ml_success": str(best_design_success),
        "bounds_checked": checked_bounds,
        "result": "PASS",
        "interpretation": "Tiny exact checks; some finite bounds are deliberately loose.",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    default_output = Path(__file__).resolve().parents[1] / "evidence" / "exact_validation.json"
    parser.add_argument("--output", type=Path, default=default_output)
    args = parser.parse_args()
    started = time.time()
    report = {
        "title": "Exact finite arithmetic checks for noisy alternating-form recovery",
        "method": "Exhaustive enumeration; integer and rational arithmetic",
        "scope": "Checks identities and finite instances; does not formally verify the asymptotic proof.",
        "field_checks": [],
        "all_matrix_pairing_checks": [],
        "rank_distribution_checks": [],
        "noise_checks": [],
    }
    for q, exhaustive_n in ((2, 4), (3, 3), (4, 3)):
        field = Field(q)
        field_assertions = check_field(field)
        report["field_checks"].append({
            "q": q, "assertions": field_assertions,
            "model": "GF(2)[x]/(x^2+x+1)" if q == 4 else f"integers modulo {q}",
            "result": "PASS",
        })
        report["all_matrix_pairing_checks"].append(exhaustive_pairings(field, exhaustive_n))
        report["rank_distribution_checks"].append(exhaustive_rank_counts(field, 4))
        for noise_name, roots in noise_roots(q):
            item = {"q": q, "noise": noise_name}
            item["bhattacharyya"] = [bhattacharyya_checks(field, rank, roots) for rank in (2, 4)]
            item["likelihood_volume"] = likelihood_volume_checks(field, roots)
            item["exact_small_ml"] = exact_small_ml(field, roots)
            report["noise_checks"].append(item)
    report["result"] = "PASS"
    report["runtime_seconds"] = round(time.time() - started, 3)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({
        "result": report["result"],
        "fields": [2, 3, 4],
        "all_matrix_pairing_cases": len(report["all_matrix_pairing_checks"]),
        "rank_distribution_cases": len(report["rank_distribution_checks"]),
        "noise_models": len(report["noise_checks"]),
        "runtime_seconds": report["runtime_seconds"],
        "output": str(args.output),
    }, indent=2))


if __name__ == "__main__":
    main()


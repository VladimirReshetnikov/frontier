"""Meaningful exact-arithmetic and completeness tests for the synthetic checker."""

from copy import deepcopy
from fractions import Fraction
import json
from pathlib import Path
import unittest

from finite_certificate import (
    CertificateFormatError, GaussianRational, candidate_primes,
    horner_value_and_derivative, loads_certificate, lower_comparison,
    parse_gaussian, select_first_prime,
)

HERE = Path(__file__).resolve().parent


def encoded(real=0, imag=0):
    real, imag = Fraction(real), Fraction(imag)
    return {
        "re": [real.numerator, real.denominator],
        "im": [imag.numerator, imag.denominator],
    }


def one_polynomial(coefficients, point=0, *, B=4, M=1):
    return {
        "schema_version": 1,
        "data_kind": "artificial_polynomial_test",
        "parameters": {"q": 8, "a": 7, "D": 7, "B": B, "M": M},
        "required_slots": ["only_slot"],
        "required_node_ids": ["only_node"],
        "nodes": [{"id": "only_node", "z": encoded(point)}],
        "candidates": [{
            "d": 7,
            "tables": [{"slot": "only_slot", "coefficients_ascending": coefficients}],
        }],
    }


class FiniteCertificateTests(unittest.TestCase):
    def setUp(self):
        self.demo = loads_certificate(
            (HERE / "synthetic_examples.json").read_text(encoding="utf-8")
        )

    def test_first_prime_and_complete_evaluated_rows(self):
        report = select_first_prime(self.demo)
        self.assertEqual(report["selected_prime"], 23)
        self.assertEqual(report["candidates_evaluated"], [7, 23])
        self.assertEqual(report["candidates_not_evaluated"], [31])
        self.assertEqual(len(report["candidate_reports"][0]["rows"]), 12)
        self.assertEqual(len(report["candidate_reports"][1]["rows"]), 12)
        self.assertFalse(report["candidate_reports"][0]["passed"])
        self.assertTrue(report["candidate_reports"][1]["passed"])

    def test_selection_uses_numerical_prime_order(self):
        self.demo["candidates"].reverse()
        self.assertEqual(select_first_prime(self.demo)["selected_prime"], 23)

    def test_candidate_primality_and_residue(self):
        self.assertEqual(candidate_primes(8, 7, 31), (7, 23, 31))
        self.assertNotIn(15, candidate_primes(8, 7, 31))

    def test_squares_both_sides_of_lower_bound(self):
        # |1/4|=2/8 is accepted. Comparing |z|^2 with 2/8 or 1/8
        # instead of (2/8)^2 would wrongly reject this boundary.
        report = select_first_prime(one_polynomial([encoded(Fraction(1, 4))], B=8))
        self.assertEqual(report["selected_prime"], 7)
        row = report["candidate_reports"][0]["rows"][0]
        self.assertEqual(row["margin_test"]["left"], 64)
        self.assertEqual(row["margin_test"]["right"], 64)

    def test_certificate_requires_two_over_B_not_one_over_B(self):
        # 1/8 < 3/16 < 2/8. The consumer's weaker 1/B threshold is
        # deliberately insufficient for the certificate test.
        report = select_first_prime(one_polynomial([encoded(Fraction(3, 16))], B=8))
        self.assertIsNone(report["selected_prime"])

    def test_complex_pythagorean_boundary_is_inclusive(self):
        value = GaussianRational(Fraction(3, 10), Fraction(4, 10))
        comparison = lower_comparison(value, 2, 4)
        self.assertTrue(comparison["passed"])
        self.assertEqual(comparison["left"], comparison["right"])

    def test_simultaneous_horner_complex_derivative(self):
        # P(z)=(1+2i)+(3-i)z+2z^2 at z=i:
        # P(i)=5i and P'(i)=3+3i.
        coefficients = [
            GaussianRational(Fraction(1), Fraction(2)),
            GaussianRational(Fraction(3), Fraction(-1)),
            GaussianRational(Fraction(2), Fraction(0)),
        ]
        value, derivative = horner_value_and_derivative(
            coefficients, GaussianRational(Fraction(0), Fraction(1))
        )
        self.assertEqual(value, GaussianRational(Fraction(0), Fraction(5)))
        self.assertEqual(derivative, GaussianRational(Fraction(3), Fraction(3)))

    def test_derivative_boundary_is_inclusive(self):
        report = select_first_prime(
            one_polynomial([encoded(0), encoded(1)], point=1, B=2, M=1)
        )
        self.assertEqual(report["selected_prime"], 7)
        row = report["candidate_reports"][0]["rows"][0]
        self.assertEqual(row["slope_test"]["left"], row["slope_test"]["right"])

    def test_derivative_failure_rejects_despite_large_value(self):
        report = select_first_prime(one_polynomial([encoded(10), encoded(2)], M=1))
        row = report["candidate_reports"][0]["rows"][0]
        self.assertTrue(row["margin_test"]["passed"])
        self.assertFalse(row["slope_test"]["passed"])
        self.assertIsNone(report["selected_prime"])
        self.assertEqual(report["status"], "no_passing_prime")

    def test_every_slot_and_node_is_tested(self):
        candidate = self.demo["candidates"][0]
        for table in candidate["tables"]:
            table["coefficients_ascending"] = [encoded(1)]
        # Only the final slot at the final point i has a zero.
        candidate["tables"][-1]["coefficients_ascending"] = [
            encoded(1), encoded(0), encoded(1)
        ]
        report = select_first_prime(self.demo)
        self.assertEqual(report["selected_prime"], 23)
        last_row = report["candidate_reports"][0]["rows"][-1]
        self.assertEqual(last_row["slot"], "principal_slot")
        self.assertEqual(last_row["node_id"], "upper")
        self.assertFalse(last_row["margin_test"]["passed"])

    def test_bound_D_is_inclusive(self):
        self.demo["candidates"][1]["tables"][2]["coefficients_ascending"] = [encoded(0)]
        report = select_first_prime(self.demo)
        self.assertEqual(report["selected_prime"], 31)
        self.assertEqual(report["candidates_evaluated"], [7, 23, 31])

    def test_missing_earlier_candidate_is_an_error(self):
        self.demo["candidates"].pop(0)
        with self.assertRaisesRegex(CertificateFormatError, "candidate coverage"):
            select_first_prime(self.demo)

    def test_missing_later_candidate_is_also_an_error_for_complete_schema(self):
        self.demo["candidates"].pop()
        with self.assertRaisesRegex(CertificateFormatError, "candidate coverage"):
            select_first_prime(self.demo)

    def test_duplicate_candidate_is_an_error(self):
        self.demo["candidates"].append(deepcopy(self.demo["candidates"][0]))
        with self.assertRaisesRegex(CertificateFormatError, "duplicate candidate"):
            select_first_prime(self.demo)

    def test_nonprime_extra_candidate_is_an_error(self):
        extra = deepcopy(self.demo["candidates"][0])
        extra["d"] = 15
        self.demo["candidates"].append(extra)
        with self.assertRaisesRegex(CertificateFormatError, "candidate coverage"):
            select_first_prime(self.demo)

    def test_missing_slot_is_an_error(self):
        self.demo["candidates"][0]["tables"].pop()
        with self.assertRaisesRegex(CertificateFormatError, "slot coverage"):
            select_first_prime(self.demo)

    def test_duplicate_slot_is_an_error(self):
        tables = self.demo["candidates"][0]["tables"]
        tables.append(deepcopy(tables[0]))
        with self.assertRaisesRegex(CertificateFormatError, "duplicate slot"):
            select_first_prime(self.demo)

    def test_missing_node_is_an_error(self):
        self.demo["nodes"].pop()
        with self.assertRaisesRegex(CertificateFormatError, "node coverage"):
            select_first_prime(self.demo)

    def test_duplicate_node_is_an_error(self):
        self.demo["nodes"].append(deepcopy(self.demo["nodes"][0]))
        with self.assertRaisesRegex(CertificateFormatError, "duplicate node"):
            select_first_prime(self.demo)

    def test_empty_requirements_are_rejected(self):
        for key in ["required_slots", "required_node_ids"]:
            data = deepcopy(self.demo)
            data[key] = []
            with self.subTest(key=key):
                with self.assertRaisesRegex(CertificateFormatError, "must not be empty"):
                    select_first_prime(data)

    def test_denominators_must_be_positive_exact_integers(self):
        for denominator in [0, -1, True, 2.0]:
            with self.subTest(denominator=denominator):
                with self.assertRaises(CertificateFormatError):
                    parse_gaussian({"re": [1, denominator], "im": [0, 1]}, "test")

    def test_duplicate_json_keys_are_rejected(self):
        with self.assertRaisesRegex(CertificateFormatError, "duplicate JSON"):
            loads_certificate('{"schema_version": 1, "schema_version": 1}')


if __name__ == "__main__":
    unittest.main()

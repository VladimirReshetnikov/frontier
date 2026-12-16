"""Exact tests of source binding, algebra, and formula compilation.

No numerical solve is used.  Algebra tests compare independent quaternion
products and rational/surd evaluations, and the corpus is not an asymptotic
complexity experiment.
"""
from copy import deepcopy
from fractions import Fraction as Q
import json
from pathlib import Path
import random
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import unknot_checkpoint as uc
from vendor_fastunknot.two_meridian import two_meridian_decide, verify_two_meridian_certificate


class Sqrt3:
    """Independent exact arithmetic in Q[sqrt(3)]."""
    def __init__(self, a=0, b=0):
        if isinstance(a, Sqrt3):
            self.a, self.b = a.a, a.b
        else:
            self.a, self.b = Q(a), Q(b)
    def __add__(self, other):
        other = Sqrt3(other)
        return Sqrt3(self.a+other.a, self.b+other.b)
    __radd__ = __add__
    def __neg__(self):
        return Sqrt3(-self.a, -self.b)
    def __sub__(self, other):
        return self+-Sqrt3(other)
    def __rsub__(self, other):
        return Sqrt3(other)+-self
    def __mul__(self, other):
        other = Sqrt3(other)
        return Sqrt3(self.a*other.a+3*self.b*other.b,
                     self.a*other.b+self.b*other.a)
    __rmul__ = __mul__
    def __pow__(self, n):
        result, base = Sqrt3(1), self
        while n:
            if n & 1:
                result *= base
            n //= 2
            base *= base
        return result
    def __eq__(self, other):
        other = Sqrt3(other)
        return self.a == other.a and self.b == other.b


def quaternion_multiply(q, r):
    a, b, c, d = q
    e, f, g, h = r
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)


def sphere(p, q):
    den = 1+p*p+q*q
    return (2*p/den, 2*q/den, (1-p*p-q*q)/den)


def get(name):
    return uc.load_model(ROOT/"examples"/(name+".json"))


class CompilerTests(unittest.TestCase):
    def test_reflection_against_independent_quaternions(self):
        rng = random.Random(8451)
        ring = uc.SparseRing(list("abcdef"))
        over = [ring.variable(j) for j in range(3)]
        source = [ring.variable(j+3) for j in range(3)]
        reflected = ring.reflect(over, source)
        for _ in range(120):
            v = sphere(Q(rng.randrange(-7, 8), 5), Q(rng.randrange(-7, 8), 3))
            u = sphere(Q(rng.randrange(-7, 8), 4), Q(rng.randrange(-7, 8), 7))
            expected = quaternion_multiply(quaternion_multiply((0,)+v, (0,)+u),
                                           (0,)+tuple(-a for a in v))
            self.assertEqual(expected[0], 0)
            actual = tuple(uc.evaluate(poly, v+u) for poly in reflected)
            self.assertEqual(actual, expected[1:])
            self.assertEqual(sum(x*x for x in actual), 1)

    def test_quadratic_crossing_equations_independently(self):
        ring = uc.SparseRing(["x"+str(i) for i in range(9)])
        v, u, w = [[ring.variable(3*i+j) for j in range(3)] for i in range(3)]
        scalar = ring.dot(v, [ring.add(x, y, -1) for x, y in zip(u, w)])
        vector = ring.cross(v, [ring.add(x, y) for x, y in zip(u, w)])
        rng = random.Random(810)
        for _ in range(80):
            point = tuple(Q(rng.randrange(-5, 6), 3) for _ in range(9))
            left = quaternion_multiply((0,)+point[:3], (0,)+point[3:6])
            right = quaternion_multiply((0,)+point[6:], (0,)+point[:3])
            self.assertEqual(-uc.evaluate(scalar, point), left[0]-right[0])
            self.assertEqual(tuple(uc.evaluate(p, point) for p in vector),
                             tuple(left[i]-right[i] for i in range(1, 4)))

    def test_exact_trefoil_witness_all_seed_and_checkpoints(self):
        model = get("trefoil")
        self.assertEqual(model.arcs, 3)
        # Every trefoil crossing uses the three distinct arcs.  These three
        # vectors form an equilateral triangle through the origin.
        vectors = [(Sqrt3(0), Sqrt3(0), Sqrt3(1)),
                   (Sqrt3(0, Q(1, 2)), Sqrt3(0), Sqrt3(Q(-1, 2))),
                   (Sqrt3(0, Q(-1, 2)), Sqrt3(0), Sqrt3(Q(-1, 2)))]
        for plan in (uc.all_seed_plan(model), uc.cap_plan(model, 4), uc.profile(model)["selected_plan"]):
            formula = uc.compile_formula(model, plan)
            self.assertEqual(plan["seeds"][0], 0)
            point = [x for seed in plan["seeds"][1:] for x in vectors[seed]]
            F = uc.decode_poly(formula["F"], len(point))
            G = uc.decode_poly(formula["G"], len(point))
            self.assertEqual(uc.evaluate(F, point), 0)
            nonabelian = uc.evaluate(G, point)
            self.assertEqual(nonabelian.b, 0)
            self.assertGreater(nonabelian.a, 0)
            for residual in formula["residuals"]:
                self.assertEqual(uc.evaluate(uc.decode_poly(residual["polynomial"], len(point)), point), 0)

    def test_all_original_crossing_relations_remain(self):
        model = get("figure_eight")
        formula = uc.compile_formula(model, uc.cap_plan(model, 4))
        crossing_records = [r for r in formula["residuals"] if r["kind"] == "crossing"]
        self.assertEqual([(r["crossing"], r["coordinate"]) for r in crossing_records],
                         [(i, j) for i in range(model.diagram.crossings) for j in range(4)])
        self.assertEqual(formula["crossing_relations"], [list(row) for row in model.crossings])

    def test_plan_tampering_and_source_binding(self):
        model = get("trefoil")
        plan = uc.cap_plan(model, 4)
        self.assertTrue(uc.verify_plan(model, plan))
        for key, value in [("variable_count", True), ("arc_count", 8),
                           ("max_degree_hex", "0x8"), ("score_hex", "0x1")]:
            bad = deepcopy(plan)
            bad[key] = value
            with self.assertRaises(uc.PlanError):
                uc.verify_plan(model, bad)
        bad = deepcopy(plan)
        bad["seeds"].append(bad["seeds"][0])
        with self.assertRaises(uc.PlanError):
            uc.verify_plan(model, bad)
        bad = deepcopy(plan)
        bad["derivations"][0][2] = 0
        with self.assertRaises(uc.PlanError):
            uc.verify_plan(model, bad)
        with self.assertRaises(uc.PlanError):
            uc.verify_plan(get("figure_eight"), plan)

    def test_degree_coefficient_and_overarc_bounds_on_corpus(self):
        for path in sorted((ROOT/"examples").glob("*.json")):
            model = uc.load_model(path)
            prof = uc.profile(model)
            selected = prof["selected_plan"]
            self.assertTrue(uc.verify_plan(model, selected))
            self.assertLessEqual(int(selected["score_hex"], 16), 2**max(0, model.arcs-1))
            self.assertEqual(int(selected["score_hex"], 16),
                             min(int(p["score_hex"], 16) for p in prof["candidates"]))
            over = uc.overarc_plan(model)
            self.assertLessEqual(int(over["max_degree_hex"], 16), 2*(model.arcs-len(over["seeds"]))+1)
            # Quartic construction is small enough for every named fixture.
            formula = uc.compile_formula(model, uc.all_seed_plan(model))
            F = uc.decode_poly(formula["F"], len(formula["variables"]))
            self.assertLessEqual(uc.SparseRing.degree(F), 4)
            bound = 20*(model.diagram.crossings+len(formula["plan"]["seeds"])+1)*3**6
            self.assertLessEqual(sum(abs(x) for x in F.values()), bound)
            cyclic = [Q(0), Q(0), Q(1)]*(max(0, model.arcs-1))
            self.assertEqual(uc.evaluate(F, cyclic), 0)
            self.assertEqual(uc.evaluate(uc.decode_poly(formula["G"], len(cyclic)), cyclic), 0)

    def test_overarc_replay_can_start_with_nonzero_arc(self):
        # A single seed need not have index zero; gauge is on the first seed.
        for word in ([1, 2, 3], [-1, 2, -3], [1, -2, 3, -3, 3]):
            model = uc.model_from_diagram(uc.Diagram.from_braid(4, word))
            plan = uc.overarc_plan(model)
            self.assertTrue(uc.verify_plan(model, plan))
            formula = uc.compile_formula(model, plan)
            self.assertLessEqual(formula["statistics"]["actual_F_degree"], 4*int(plan["max_degree_hex"], 16))

    def test_two_seed_known_verdicts_and_certificates(self):
        for name, expected in [("unknot", "UNKNOT"), ("hard_unknot_8", "UNKNOT"),
                               ("trefoil", "KNOTTED"), ("figure_eight", "KNOTTED")]:
            model = get(name)
            result = two_meridian_decide(model.diagram, seconds=None, max_work=None, max_attempts=None)
            self.assertEqual(result["status"], expected)
            self.assertTrue(verify_two_meridian_certificate(model.diagram, result["certificate"], max_work=None))

    def test_mirrors_relabels_and_crossing_permutations(self):
        original = get("trefoil").diagram
        variants = [original, uc.Diagram.from_braid(2, [-1, -1, -1]),
                    uc.Diagram.from_pd([[9*e+70 for e in row] for row in reversed(original.pd)]),
                    uc.Diagram.from_pd([[e ^ 1 for e in row] for row in original.pd])]
        for diagram in variants:
            model = uc.model_from_diagram(diagram)
            self.assertTrue(uc.verify_plan(model, uc.profile(model)["selected_plan"]))
            result = two_meridian_decide(diagram, seconds=None, max_work=None, max_attempts=None)
            self.assertEqual(result["status"], "KNOTTED")

    def test_malformed_and_multicomponent_input_rejected(self):
        for data in ([[0, 1, 2]], [[0, 1, 2, 3]], [[True, 0, 0, True]]):
            with self.assertRaises(uc.DiagramError):
                uc.Diagram.from_pd(data)
        with self.assertRaises(uc.DiagramError):
            uc.Diagram.from_braid(2, [1, 1])

    def test_grid_boolean_and_float_labels_rejected_api_and_cli(self):
        invalid = [{"rows": [[False, True], [0, 1]]},
                   {"x": [False, True], "o": [True, False]},
                   {"rows": [[0.0, 1.0], [0, 1]]},
                   {"x": [0.0, 1.0], "o": [1, 0]},
                   {"x": [0, 1], "o": [1.0, 0.0]}]
        with tempfile.TemporaryDirectory() as directory:
            for index, data in enumerate(invalid):
                with self.assertRaises(uc.DiagramError):
                    uc.model_from_json(data)
                path = Path(directory)/(str(index)+".json")
                path.write_text(json.dumps(data))
                with self.assertRaises(uc.DiagramError):
                    uc.load_model(path)
                for command in ("profile", "compile", "two-seed"):
                    done = subprocess.run([sys.executable, str(ROOT/"unknot_checkpoint.py"),
                                           command, str(path)], capture_output=True, text=True, check=False)
                    self.assertEqual(done.returncode, 1, done.stdout+done.stderr)
                    result = json.loads(done.stdout)
                    self.assertEqual(result["status"], "ERROR")
                    self.assertNotIn("direct_verdict", result)
                    self.assertNotIn("certificate", result)
        # The integer-valued versions remain valid crossing-free grids.
        self.assertEqual(uc.model_from_json({"rows": [[0, 1], [0, 1]]}).arcs, 0)
        self.assertEqual(uc.model_from_json({"x": [0, 1], "o": [1, 0]}).arcs, 0)

    def test_malformed_json_reports_error(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory)/"invalid.json"
            path.write_text('{"rows": [[0, 1],')
            with self.assertRaises(json.JSONDecodeError):
                uc.load_model(path)
            done = subprocess.run([sys.executable, str(ROOT/"unknot_checkpoint.py"),
                                   "compile", str(path)], capture_output=True, text=True, check=False)
            self.assertEqual(done.returncode, 1, done.stdout+done.stderr)
            self.assertEqual(json.loads(done.stdout)["status"], "ERROR")
            self.assertNotIn("direct_verdict", json.loads(done.stdout))

    def test_compiler_limits_never_return_false_verdict(self):
        model = get("trefoil")
        with self.assertRaises(uc.CompilerLimit):
            uc.compile_formula(model, uc.all_seed_plan(model), max_products=0)
        with self.assertRaises(uc.CompilerLimit):
            uc.compile_formula(model, uc.all_seed_plan(model), max_terms=0)
        result = two_meridian_decide(model.diagram, seconds=None, max_work=0, max_attempts=None)
        self.assertEqual(result["status"], "INCONCLUSIVE")

    def test_sparse_serialization_and_smt2(self):
        model = get("trefoil")
        formula = uc.compile_formula(model, uc.all_seed_plan(model))
        for key in ("F", "G"):
            self.assertEqual(uc.encode_poly(uc.decode_poly(formula[key], len(formula["variables"]))), formula[key])
        output = uc.smt2(formula)
        self.assertIn("(set-logic QF_NRA)", output)
        self.assertEqual(output.count("(assert "), 2)
        self.assertIn("(assert (= F 0))", output)
        self.assertIn("(assert (> G 0))", output)
        self.assertEqual(output.count("("), output.count(")"))
        self.assertTrue(output.endswith("(check-sat)\n"))
        with self.assertRaises(ValueError):
            uc.decode_poly([["0x0", [0]]], 1)

    def test_cli_exports_and_refuses_partial_artifacts(self):
        with tempfile.TemporaryDirectory() as directory:
            prefix = Path(directory)/"trefoil"
            command = [sys.executable, str(ROOT/"unknot_checkpoint.py"), "compile",
                       str(ROOT/"examples/trefoil.json"), "--plan", "all-seed",
                       "--output", str(prefix)]
            done = subprocess.run(command, capture_output=True, text=True, check=False)
            self.assertEqual(done.returncode, 0, done.stderr+done.stdout)
            self.assertEqual(json.loads(done.stdout)["status"], "COMPILED")
            self.assertTrue(prefix.with_suffix(".json").exists())
            self.assertTrue(prefix.with_suffix(".smt2").exists())
            incomplete = Path(directory)/"incomplete"
            stopped = subprocess.run(command[:-1]+[str(incomplete), "--max-products", "0"],
                                     capture_output=True, text=True, check=False)
            self.assertEqual(stopped.returncode, 2, stopped.stderr+stopped.stdout)
            self.assertEqual(json.loads(stopped.stdout)["status"], "INCONCLUSIVE")
            self.assertFalse(incomplete.with_suffix(".json").exists())
            self.assertFalse(incomplete.with_suffix(".smt2").exists())


if __name__ == "__main__":
    unittest.main(verbosity=2)

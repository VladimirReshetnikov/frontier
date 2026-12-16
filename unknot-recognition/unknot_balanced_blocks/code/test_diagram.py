"""Topological input tests, including convention and nonplanarity regressions."""

import copy
import unittest

from diagram import extract_bridge_data


def diagram(rows, over_pair=0):
    return {
        "crossings": [
            {"edges": list(row), "over_pair": over_pair} for row in rows
        ]
    }


TREFOIL = [[1, 4, 2, 5], [3, 6, 4, 1], [5, 2, 6, 3]]
HOPF_SHADOW = [[1, 4, 2, 3], [3, 2, 4, 1]]


class DiagramTests(unittest.TestCase):
    def test_crossing_free_circle(self):
        result = extract_bridge_data({"crossings": []})
        self.assertEqual((result["n"], result["b"]), (0, 0))
        self.assertEqual(result["component_count"], 1)
        self.assertEqual(result["underpasses"], [])

    def test_reidemeister_one_loop(self):
        result = extract_bridge_data(diagram([[0, 0, 1, 1]]))
        self.assertEqual((result["n"], result["b"]), (1, 1))
        self.assertEqual(result["face_count"], 3)
        self.assertEqual(result["underpasses"], [[(0, -1)]])
        self.assertEqual([event["dart"] for event in result["orientation_trace"]], [0, 3])
        switched = extract_bridge_data(diagram([[0, 0, 1, 1]], over_pair=1))
        self.assertEqual(switched["underpasses"], [[(0, 1)]])

    def test_trefoil_group_relations(self):
        result = extract_bridge_data(diagram(TREFOIL))
        self.assertEqual((result["n"], result["b"]), (3, 3))
        self.assertEqual(result["face_count"], 5)
        self.assertEqual(result["component_count"], 1)
        self.assertEqual(result["underpasses"], [[(2, 1)], [(0, 1)], [(1, 1)]])
        # These are the familiar trefoil relations y=z*x*z^-1,
        # z=x*y*x^-1, x=y*z*y^-1; eliminating z gives x*y*x=y*x*y.
        self.assertEqual(result["over_seed"], [0, 1, 2])
        self.assertEqual([event["dart"] for event in result["orientation_trace"]], [0, 9, 4, 1, 8, 5])

    def test_long_runs_and_repeated_seed_are_preserved(self):
        # Two nested curls have Gauss traversal O0,O1,U1,U0, hence a
        # two-crossing underpass conjugating twice by the SAME bridge seed.
        result = extract_bridge_data(diagram([[3, 2, 0, 3], [0, 1, 1, 2]]))
        self.assertEqual((result["n"], result["b"]), (2, 1))
        self.assertEqual(result["face_count"], 4)
        self.assertEqual(result["underpasses"], [[(0, 1), (0, 1)]])
        self.assertEqual(result["lengths"], [2])
        self.assertEqual(result["over_seed"], [0, 0])

    def test_mixed_signs_inside_one_underpass(self):
        result = extract_bridge_data(diagram([[3, 3, 0, 2], [0, 1, 1, 2]]))
        self.assertEqual(result["underpasses"], [[(0, 1), (0, -1)]])

    def test_mirror_changes_all_crossing_signs(self):
        result = extract_bridge_data(diagram(TREFOIL, over_pair=1))
        self.assertEqual(result["underpasses"], [[(2, -1)], [(0, -1)], [(1, -1)]])

    def test_edge_labels_do_not_affect_words(self):
        renamed = [[f"edge-{edge}" for edge in row] for row in TREFOIL]
        self.assertEqual(
            extract_bridge_data(diagram(renamed)),
            extract_bridge_data(diagram(TREFOIL)),
        )

    def test_two_planar_components_are_rejected(self):
        with self.assertRaisesRegex(ValueError, "2 components"):
            extract_bridge_data(diagram(HOPF_SHADOW))

    def test_torus_rotation_system_is_rejected(self):
        # One vertex, two loops, one face: Euler characteristic zero, genus one.
        with self.assertRaisesRegex(ValueError, "not genus zero"):
            extract_bridge_data(diagram([[0, 1, 0, 1]]))

    def test_incorrectly_converted_pd_convention_is_rejected(self):
        # This tempting three-crossing tuple is not a planar trefoil under our
        # declared CCW/opposite-strand convention (F=3, not 5).
        wrong = [[1, 6, 2, 5], [3, 2, 4, 1], [5, 4, 6, 3]]
        with self.assertRaisesRegex(ValueError, "not genus zero"):
            extract_bridge_data(diagram(wrong))

    def test_disconnected_shadow_is_rejected(self):
        with self.assertRaisesRegex(ValueError, "disconnected"):
            extract_bridge_data(diagram([[0, 0, 1, 1], [2, 2, 3, 3]]))

    def test_bad_edge_multiplicity(self):
        bad = diagram(TREFOIL)
        bad["crossings"][0]["edges"][0] = 99
        with self.assertRaisesRegex(ValueError, "expected two"):
            extract_bridge_data(bad)

    def test_invalid_schema_values(self):
        cases = [
            None,
            {},
            {"crossings": "not a list"},
            {"crossings": [None]},
            {"crossings": [{"edges": [0, 0, 1], "over_pair": 0}]},
            {"crossings": [{"edges": [0, 0, 1, 1], "over_pair": 2}]},
            {"crossings": [{"edges": [0, 0, 1, 1], "over_pair": True}]},
            {"crossings": [{"edges": [0, 0, 1, 1]}]},
            {"crossings": [{"edges": [0.0, 0.0, 1, 1], "over_pair": 0}]},
        ]
        for bad in cases:
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                extract_bridge_data(bad)

    def test_does_not_modify_input(self):
        original = diagram(TREFOIL)
        snapshot = copy.deepcopy(original)
        extract_bridge_data(original)
        self.assertEqual(original, snapshot)


if __name__ == "__main__":
    unittest.main(verbosity=2)

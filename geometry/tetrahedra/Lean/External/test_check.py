"""Negative tests for the optional replay boundary. No Lean build required."""
import importlib.util
from pathlib import Path
import subprocess
import tempfile
import unittest
from unittest.mock import patch


def load_module(name):
    spec = importlib.util.spec_from_file_location(name, Path(__file__).with_name(name+".py"))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


check = load_module("check")
arithmetic = load_module("partition104")


def log_line(name, assumptions):
    return f"'{check.NS}{name}' depends on axioms: [{', '.join(sorted(assumptions))}]\n"


class BoundaryTests(unittest.TestCase):
    def test_unreviewed_bytes(self):
        with tempfile.TemporaryDirectory() as tmp:
            for name, digest in {**check.HASHES, **check.IMPORTS}.items():
                path = check.ROOT / name
                if not path.exists():
                    path = check.ROOT.parent / "EnclosingTetrahedron" / name
                data = check.checked_bytes(path, digest)
                copy = Path(tmp) / name
                copy.write_bytes(data+b"\n")
                with self.assertRaises(ValueError):
                    check.checked_bytes(copy, digest)

    def test_only_the_named_lemma_can_use_the_external_assumption(self):
        pure = "".join(log_line(name, check.BASE) for name in check.PURE)
        opt = log_line("External.narrow_box_reserve", check.BASE | {check.EXTRA})
        check.audit(pure, False)
        check.audit(pure+opt, True)
        for invalid in (pure, pure+opt+opt, pure+pure+opt, pure+opt.replace(check.EXTRA, "sorryAx"),
                        pure.replace("Quot.sound", check.EXTRA)+opt, pure+opt.replace("Quot.sound", "sorryAx")):
            with self.assertRaises(ValueError):
                check.audit(invalid, True)
        with self.assertRaises(ValueError):
            check.audit(pure+opt, False)

    def test_bad_run_never_reaches_lean(self):
        for output, error in [(check.REPORT.splitlines()[0], ""), (check.REPORT, "warning"),
                              (check.REPORT.replace("5866", "5865"), "")]:
            with patch.object(check.sys, "argv", ["check.py"]), patch.object(
                check.subprocess, "run", return_value=subprocess.CompletedProcess([], 0, output, error)
            ) as run, self.assertRaises(ValueError):
                try:
                    check.main()
                finally:
                    self.assertEqual(run.call_count, 1)

    def test_canonical_labels(self):
        blocks = list(arithmetic.partitions())
        self.assertEqual(len(blocks), 65)
        self.assertEqual(len(set(blocks)), 65)
        for pattern in blocks:
            self.assertEqual(set(pattern), set(range(4)))
            for i, value in enumerate(pattern):
                self.assertTrue(set(range(value)).issubset(pattern[:i]))


if __name__ == "__main__":
    unittest.main()

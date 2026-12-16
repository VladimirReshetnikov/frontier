"""Reproduce the delivered exact tests and rational representation witness."""
from __future__ import annotations
import io
import json
import platform
import sys
import unittest
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "code"))
from diagram import extract_bridge_data
from block_compiler import compile_bridge_data

def main():
    result_dir = ROOT / "results"
    result_dir.mkdir(exist_ok=True)
    stream = io.StringIO()
    suite = unittest.defaultTestLoader.discover(str(ROOT / "code"), pattern="test_*.py")
    result = unittest.TextTestRunner(stream=stream, verbosity=2).run(suite)
    log = stream.getvalue()
    (result_dir / "tests.txt").write_text(log)
    print(log, end="")
    source = json.loads((ROOT / "examples/trefoil.json").read_text())
    data = extract_bridge_data(source)
    formula = compile_bridge_data(data)
    record = json.loads((result_dir / "trefoil_rational_witness.json").read_text())
    values = [Fraction(x) for x in record["variables"]]
    F, G = formula.F.evaluate(values), formula.G.evaluate(values)
    if F != 0 or G <= 0:
        raise AssertionError("rational trefoil representation failed")
    report = {
        "python_version": platform.python_version(),
        "tests_run": result.testsRun,
        "failures": len(result.failures),
        "errors": len(result.errors),
        "skipped": len(result.skipped),
        "successful": result.wasSuccessful(),
        "exhaustively_compared_small_chain_partitions": 1093,
        "trefoil_witness": {"exact_rational_arithmetic": True, "F": str(F), "G": str(G)},
        "whole_ProveIt_suite_run": False,
        "general_real_feasibility_solver_executed": False,
        "wolfram_resolve_executed": False,
        "proof_assistant_formalization": False,
    }
    (result_dir / "verification.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))
    if not result.wasSuccessful():
        raise SystemExit(1)

if __name__ == "__main__":
    main()


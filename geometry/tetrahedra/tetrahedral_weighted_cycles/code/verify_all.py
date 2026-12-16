#!/usr/bin/env python3
"""Run every included exact verification; no third-party packages required."""
from pathlib import Path
import subprocess
import sys


directory = Path(__file__).resolve().parent
programs = (
    "verify_weighted_cycles.py",
    "verify_weighted_cycles_independent.py",
    "verify_constants.py",
    "verify_symmetric_obstruction.py",
    "verify_perturbed_latin_obstruction.py",
)

if __name__ == "__main__":
    for name in programs:
        result = subprocess.run([sys.executable, str(directory / name)],
                                text=True, capture_output=True)
        print(f"=== {name} ===", flush=True)
        print(result.stdout, end="", flush=True)
        if result.stderr:
            print(result.stderr, file=sys.stderr, end="", flush=True)
        if result.returncode:
            raise SystemExit(result.returncode)
    print("ALL INCLUDED EXACT VERIFICATIONS PASSED")

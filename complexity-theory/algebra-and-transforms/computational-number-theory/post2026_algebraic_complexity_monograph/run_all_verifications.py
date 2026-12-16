#!/usr/bin/env python3
"""Run the finite examples for the algebraic complexity monograph and its group-algebra companion."""

import subprocess
import sys
from pathlib import Path

SCRIPTS = [
    "../../fourier-algorithms/nonabelian_harmonic_complexity/verify_nonabelian_complexity.py",
    "verify_character_generators.py",
    "verify_post_erh_tensor_complexity.py",
    "verify_small_char_dlp_and_ec_lattices.py",
    "verify_algebraic_tori_and_jacobians.py",
]

def main():
    here = Path(__file__).resolve().parent
    for idx, script in enumerate(SCRIPTS, 1):
        print("=" * 78)
        print(f"[{idx}/{len(SCRIPTS)}] Executing {script} ...")
        print("=" * 78)
        proc = subprocess.run([sys.executable, "-B", str((here / script).resolve())], check=False)
        if proc.returncode != 0:
            print(f"ERROR: {script} failed with exit code {proc.returncode}", file=sys.stderr)
            sys.exit(proc.returncode)
    print("\n" + "=" * 78)
    print("All finite checks passed.")
    print("=" * 78)

if __name__ == "__main__":
    main()

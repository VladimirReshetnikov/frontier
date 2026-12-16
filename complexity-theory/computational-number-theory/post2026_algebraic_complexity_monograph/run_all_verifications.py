#!/usr/bin/env python3
"""
Unified Master Verification Runner for:
  Post-2026 Algebraic and Number-Theoretical Complexity Monograph
Executes all four standalone verification modules sequentially:
  1. verify_nonabelian_complexity.py          (Pillar I: Wedderburn 9/4 laws & Non-Abelian DFTs)
  2. verify_post_erh_tensor_complexity.py     (Pillar I/II: Simple Lie-type DFTs, Post-ERH & Z/2^qZ circuits)
  3. verify_small_char_dlp_and_ec_lattices.py (Pillar III/IV: Small-char P-time DLP, Matrix & EC Lattices)
  4. verify_algebraic_tori_and_jacobians.py   (Pillar IV: Cyclotomic Tori & Rank-4 Genus-2 Jacobians)
"""

import subprocess
import sys
from pathlib import Path

SCRIPTS = [
    "verify_nonabelian_complexity.py",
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
        proc = subprocess.run([sys.executable, str(here / script)], check=False)
        if proc.returncode != 0:
            print(f"ERROR: {script} failed with exit code {proc.returncode}", file=sys.stderr)
            sys.exit(proc.returncode)
    print("\n" + "=" * 78)
    print("ALL UNIFIED MONOGRAPH VERIFICATION MODULES PASSED 100%!")
    print("=" * 78)

if __name__ == "__main__":
    main()

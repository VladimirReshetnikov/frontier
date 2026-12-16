#!/usr/bin/env python3
"""Short exact checks, including the complete finite execution-record audit.

This does not repeat the C++ traversal. See finite/run_finite.py for that.
No scipy, sympy, numpy, or other third-party package is needed.
"""
from pathlib import Path
from fractions import Fraction as F
import subprocess
import json
import sys
import time

ROOT = Path(__file__).resolve().parent.parent


def main():
    if not __debug__:
        raise SystemExit("Assertions must be enabled; do not run with -O.")
    params = json.loads((ROOT/"verification/envelope_params.json").read_text())
    dual = json.loads((ROOT/"verification/diagonal_candidate.json").read_text())
    assert F(params["beta"]) == F(dual["uniform"]["beta"]["rational"]) == F(5, 2)
    assert F(params["e"]) == F(dual["uniform"]["e"]["rational"]) == F(6819, 100000)
    assert F(params["d"]) == F(dual["uniform"]["d"]["rational"]) == F(31170461, 500000000)
    commands = [
        ["code/check_diagonals.py"],
        ["code/check_diagonal_independent.py"],
        ["code/check_sharp_envelope.py", "verification/envelope_params.json",
         "--output", "verification/envelope_certificate.json"],
        ["code/check_sharp_envelope_interpolation.py",
         "verification/envelope_certificate.json",
         "--output", "verification/envelope_independent_checked.json"],
        ["code/check_forced_amplification.py", "verification/envelope_params.json",
         "--output", "verification/amplification_checked.json"],
        ["code/check_combined_transfer.py", "--output", "verification/transfer_checked.json"],
        ["finite/audit_finite_1636.py"],
        ["finite/audit_fresh_records_1636.py", "verification/fresh_theta1636"],
    ]
    records = []
    for n, args in enumerate(commands, 1):
        started = time.monotonic()
        p = subprocess.run([sys.executable, *args], cwd=ROOT,
                           text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        log = ROOT/"verification"/f"short_check_{n:02}.log"
        log.write_text(p.stdout)
        records.append({"command": [sys.executable, *args], "returncode": p.returncode,
                        "log": log.name, "seconds": time.monotonic()-started})
        print(("PASS" if p.returncode == 0 else "FAIL"), args[0], flush=True)
        if p.returncode:
            print(p.stdout)
            raise SystemExit(p.returncode)
    result = {"status": "ALL SHORT CHECKS PASS", "commands": records,
              "scope": "Exact analytic certificates plus source, arithmetic, coverage, and finite execution-record audit. Does not repeat the full C++ traversal."}
    (ROOT/"verification/final_checks.json").write_text(json.dumps(result, indent=2)+"\n")
    print(result["status"])


if __name__ == "__main__":
    main()

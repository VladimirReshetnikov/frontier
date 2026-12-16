#!/usr/bin/env python3
"""Replay the new analytic proof and audit the supplied complete finite premise.

Only Python's standard library is required. This does not execute a new
native finite traversal. See README.md for that separate operation.
"""
from pathlib import Path
import argparse
import hashlib
import json
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
EXPECTED = "3d15c4ff3a1aded715e4936efbcf4a88922f883ebec5196e621b01133c36f291"


def require(condition, message):
    if not condition:
        raise SystemExit(message)


def main():
    require(__debug__, "Do not disable assertions with Python -O.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT/"verification/replay")
    args = parser.parse_args()
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    params = ROOT/"code/depth_strata_parameters.json"
    require(hashlib.sha256(params.read_bytes()).hexdigest() == EXPECTED,
            "Unexpected analytic parameter file.")
    python = sys.executable
    jobs = [
        ("primary analytic proof", ROOT,
         ["code/verify_depth_strata.py", "--output", str(output/"analytic")]),
        ("independent analytic reconstruction", ROOT,
         ["code/verify_strata_independent.py", "--params", str(params),
          "--certificate-directory", str(output/"analytic"),
          "--output", str(output/"independent.json")]),
        ("exact scalar transfer", ROOT,
         ["code/verify_transfer.py", "--params", str(params),
          "--output", str(output/"transfer.json")]),
        ("independent scalar transfer", ROOT,
         ["code/verify_transfer_independent.py", "--params", str(params),
          "--output", str(output/"independent_transfer.json")]),
        ("independent finite source arithmetic", ROOT,
         ["code/audit_finite_source_independent.py"]),
        ("new independent complete finite inventory and record audit", ROOT,
         ["code/audit_supplied_finite.py", str(ROOT/"finite"),
          "--output", str(output/"finite_current_audit.json")]),
        ("supplied finite arithmetic audit", ROOT/"finite",
         ["code/audit_finite_parameters.py", "41", "25", "16928", "8192",
          "--source", "code/verify_contacts.cpp",
          "--output", str(output/"finite_arithmetic.json")]),
        ("supplied complete finite record audit", ROOT/"finite",
         ["code/audit_records.py", "verification/primary",
          "--source", "code/verify_contacts.cpp",
          "--output", str(output/"finite_records.json")]),
        ("parameter-specific finite recheck", ROOT/"finite",
         ["code/recheck_finite_1640.py", "--source", "code/verify_contacts.cpp",
          "--records", "verification/primary",
          "--output", str(output/"finite_recheck.json")]),
    ]
    checks = []
    for number, (description, cwd, arguments) in enumerate(jobs, 1):
        log = output/f"step_{number:02d}.log"
        with log.open("w") as stream:
            result = subprocess.run([python, *arguments], cwd=cwd,
                                    stdout=stream, stderr=subprocess.STDOUT)
        require(result.returncode == 0, f"FAILED: {description}; see {log}")
        checks.append({"description": description, "status": "PASS", "log": log.name})
        print("PASS:", description, flush=True)
    a = json.loads((output/"analytic/summary.json").read_text())
    independent = json.loads((output/"independent.json").read_text())
    transfer = json.loads((output/"transfer.json").read_text())
    independent_transfer = json.loads((output/"independent_transfer.json").read_text())
    finite = json.loads((output/"finite_current_audit.json").read_text())
    for report in [a, independent, transfer, independent_transfer]:
        require(report["parameter_sha256"] == EXPECTED,
                "A component used a different parameter file.")
        require(report["status"] == "PASS", "A component did not pass.")
    require(finite["root_count"] == 125 and finite["unresolved_cases"] == 0,
            "The supplied finite domain is incomplete.")
    require(transfer["below_7_63"], "The below-7.63 comparison failed.")
    summary = {
        "status": "ALL CHECKS PASS",
        "scope": "Fresh exact analytic and scalar replay, and complete audit of supplied finite source/records. No new native finite traversal.",
        "parameter_sha256": EXPECTED,
        "checks": checks,
        "analytic_bin_count": a["bin_count"],
        "analytic_dual_count": a["diagonal_certificate_count"],
        "analytic_vertex_count": a["amplification_vertex_count"],
        "polynomial_interval_count": a["polynomial_interval_count"],
        "recorded_Bernstein_coefficients": a["polynomial_bernstein_coefficient_count"],
        "independent_Bernstein_coefficients": independent["independent_polynomial_coefficients"],
        "finite_case_count": finite["root_count"],
        "finite_totals": finite["complete_supplied_counts"],
        "upper_endpoint": transfer["display"]["upper_endpoint"],
        "previous_upper_endpoint": transfer["display"]["previous_upper_endpoint"],
        "decrease": transfer["display"]["decrease"],
        "below_7_63": True,
    }
    (output/"summary.json").write_text(json.dumps(summary, indent=2)+"\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()

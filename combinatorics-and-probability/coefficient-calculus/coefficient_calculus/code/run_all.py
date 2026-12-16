#!/usr/bin/env python3
"""Run all exact verification scripts and record their unabridged output."""

import json
from pathlib import Path
import subprocess
import sys


def main():
    root = Path(__file__).resolve().parent.parent
    scripts = (
        "verify_implicit.py",
        "verify_weighted_certificates.py",
        "verify_bell_repair.py",
        "verify_stirling_bounds.py",
    )
    report = {}
    for name in scripts:
        result = subprocess.run(
            [sys.executable, str(root / "code" / name)],
            cwd=root,
            capture_output=True,
            text=True,
        )
        entry = {"exit_code": result.returncode, "output": result.stdout}
        if result.stderr:
            entry["stderr"] = result.stderr
        report[name] = entry
        print(f"{name}: {'passed' if result.returncode == 0 else 'FAILED'}", flush=True)
    (root / "verification_results.json").write_text(
        json.dumps(report, indent=2) + "\n", encoding="utf-8"
    )
    return int(any(entry["exit_code"] != 0 for entry in report.values()))


if __name__ == "__main__":
    raise SystemExit(main())

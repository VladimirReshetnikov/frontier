#!/usr/bin/env python3
"""Record the pinned source used in the report; this is not a Lean proof check.

Usage: python3 code/audit_source.py /path/to/ProveIt
The checkout must already be at the exact recorded commit. No network access,
checkout mutation, dependency installation, or compilation is performed.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import subprocess


PIN = "ce67454d4cffeda1deda91a351761ebf1b902655"
REPO = "https://github.com/VladimirReshetnikov/ProveIt"
BASE = "Analysis/GeneralizedRiemannHypothesis/Lean/grh/"
PATHS = [
    BASE + "src/Main.lean",
    BASE + "src/Statements.lean",
    BASE + "src/Lib/Analytic/SignedLaplaceCutoff.lean",
    BASE + "src/Lib/Analytic/LaplaceMoments.lean",
    BASE + "src/New/Reduction/Zeros/PrimeCutoff.lean",
    BASE + "src/New/Reduction/Zeros/PrimeError.lean",
    BASE + "README.md",
    BASE + "lean-toolchain",
    BASE + "lake-manifest.json",
    "Analysis/GeneralizedRiemannHypothesis/docs/guide/chapters/transform.tex",
    "Analysis/GeneralizedRiemannHypothesis/docs/proposals/dirichlet-grh-prime-windows/prime-windows/prime-windows.tex",
]
DECLARATIONS = {
    BASE + "src/Main.lean": ["LFunction_eq_zero_re"],
    BASE + "src/Statements.lean": ["DirichletLZerosOnLine"],
    BASE + "src/Lib/Analytic/SignedLaplaceCutoff.lean": [
        "HasAnalyticLaplaceGerm",
        "eventually_exists_signed_gammaWindow",
    ],
    BASE + "src/New/Reduction/Zeros/PrimeCutoff.lean": [
        "eventually_exists_primeRemainder_signed_window"
    ],
}


def git(checkout: Path, *args: str) -> bytes:
    return subprocess.check_output(["git", "-C", str(checkout), *args])


def audit(checkout: Path) -> dict:
    head = git(checkout, "rev-parse", "HEAD").decode().strip()
    if head != PIN:
        raise SystemExit(f"Expected checkout at {PIN}; found {head}.")
    entries = []
    blobs = {}
    for path in PATHS:
        data = git(checkout, "show", f"{PIN}:{path}")
        blobs[path] = data
        blob_oid = git(checkout, "rev-parse", f"{PIN}:{path}").decode().strip()
        working_path = checkout / path
        entry = {
            "path": path,
            "pinned_url": f"{REPO}/blob/{PIN}/{path}",
            "git_blob_oid": blob_oid,
            "sha256": hashlib.sha256(data).hexdigest(),
            "bytes": len(data),
            "worktree_present": working_path.is_file(),
        }
        if working_path.is_file():
            entry["worktree_matches_pinned_blob"] = working_path.read_bytes() == data
        identifiers = DECLARATIONS.get(path, [])
        if identifiers:
            lines = data.decode("utf-8").splitlines()
            entry["declaration_locations"] = []
            for identifier in identifiers:
                matches = [
                    i + 1
                    for i, line in enumerate(lines)
                    if identifier in line
                    and line.lstrip().startswith(("def ", "lemma ", "theorem "))
                ]
                if not matches:
                    raise AssertionError(f"Declaration not found: {identifier}")
                entry["declaration_locations"].append(
                    {"identifier": identifier, "lines": matches}
                )
        entries.append(entry)
    lake = json.loads(blobs[BASE + "lake-manifest.json"])
    mathlib = [p for p in lake.get("packages", []) if p.get("name") == "mathlib"]
    return {
        "schema": "positive-balance-source-audit-v1",
        "repository": REPO,
        "commit": PIN,
        "commit_time": git(checkout, "show", "-s", "--format=%cI", PIN).decode().strip(),
        "lean_toolchain_declared_by_source": blobs[BASE + "lean-toolchain"].decode().strip(),
        "mathlib_manifest_entries": mathlib,
        "files": entries,
        "scope": {
            "source_identity_and_declaration_presence_checked": True,
            "lean_kernel_build_run_in_this_task": False,
            "new_results_formalized_in_lean": False,
            "claim": "Read-only provenance of the cited source, not verification of its proofs.",
        },
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("checkout", type=Path)
    parser.add_argument(
        "--output", type=Path,
        default=Path(__file__).resolve().parents[1] / "evidence/source_audit.json",
    )
    args = parser.parse_args()
    result = audit(args.checkout.resolve())
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(f"Recorded {len(result['files'])} pinned files at {PIN}.")
    print("Scope: source provenance only; no Lean kernel build was run.")
    print(f"Audit: {args.output}")


if __name__ == "__main__":
    main()

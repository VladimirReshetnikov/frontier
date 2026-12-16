#!/usr/bin/env python3
"""Audit the complete 125-case primary record (not a traversal replay)."""
from pathlib import Path
from fractions import Fraction
import argparse
import hashlib
import json
import re

ROOT = Path(__file__).resolve().parent.parent
PARAMETERS = ["327", "200", "16922", "8192", "16922"]
SOURCE_HASH = "2bba2e7cb83400ba669f7ee3ed1ca949794e2d75d2911e2c311c6589c38baa9b"
PATTERN = re.compile(r"^pattern (\d+) nodes=(\d+) total=(\d+) defectleaves=(\d+)$")
PASS = re.compile(
    r"^PASS cases\[(\d+),(\d+)\) nodes=(\d+) good=(\d+) empty=(\d+) "
    r"binary=(\d+) ternary=(\d+) quaternary=(\d+) defectleaves=(\d+) "
    r"maxdepth=(\d+) seconds=([0-9.]+)$"
)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def audit(directory):
    source = ROOT / "code" / "verify_contacts.cpp"
    assert digest(source) == SOURCE_HASH, "The primary source changed"
    manifest = json.loads((directory / "run_manifest.json").read_text())
    assert manifest["source_sha256"] == SOURCE_HASH
    assert manifest["parameters"] == PARAMETERS
    command = manifest["compiler_command"]
    assert "-std=c++17" in command
    assert not any("NDEBUG" in arg for arg in command)
    ranges = [tuple(x) for x in manifest["ranges"]]
    assert sorted(ranges) == [(j, min(j + 5, 125)) for j in range(0, 125, 5)]
    records = sorted(manifest["results"], key=lambda x: x["start"])
    assert len(records) == len(ranges), "Incomplete execution manifest"
    names = ["nodes", "good", "empty", "binary", "ternary", "quaternary", "defectleaves"]
    totals = dict.fromkeys(names, 0)
    totals["maxdepth"] = 0
    cases, checked = [], []
    expected_header = (
        "theta 327/200 D 16922/8192 R<=35343/10000 Q=2^20 Cover "
        "(635000,509546)/1000000 (509546,635000)/1000000 "
        "(596200,557285)/1000000 (557285,596200)/1000000 "
        "(557400,557400)/1000000"
    )
    for record in records:
        a, b = record["start"], record["end"]
        assert (a, b) in ranges and record["returncode"] == 0
        path = directory / record["log"]
        assert digest(path) == record["sha256"]
        lines = path.read_text().splitlines()
        assert lines[0] == "gapdepth 16922/8192 kappa=16922/16922 defect=468627/1000000"
        assert lines[1] == expected_header
        assert len(lines) == 3 + b - a
        cumulative, previous_defects = 0, 0
        for expected, line in zip(range(a, b), lines[2:-1]):
            match = PATTERN.fullmatch(line)
            assert match, line
            case, nodes, total, defects = map(int, match.groups())
            assert case == expected and nodes > 0
            cumulative += nodes
            assert cumulative == total and defects >= previous_defects
            cases.append({"case": case, "nodes": nodes, "defectleaves": defects - previous_defects})
            previous_defects = defects
        match = PASS.fullmatch(lines[-1])
        assert match, lines[-1]
        values = list(map(int, match.groups()[:-1]))
        assert values[:2] == [a, b]
        counts = dict(zip(names + ["maxdepth"], values[2:]))
        n, g, e, binary, ternary, quaternary, defects, depth = values[2:]
        assert n == cumulative
        assert defects == previous_defects <= g
        assert n == g + e + binary + ternary + quaternary
        assert n == (b - a) + 2 * binary + 3 * ternary + 4 * quaternary
        assert depth < 90 and n <= 20_000_000
        for name in names:
            totals[name] += counts[name]
        totals["maxdepth"] = max(totals["maxdepth"], depth)
        checked.append({"start": a, "end": b, **counts, "log": path.name, "sha256": digest(path)})
    cases.sort(key=lambda x: x["case"])
    assert [x["case"] for x in cases] == list(range(125))
    assert totals["nodes"] == 125 + 2 * totals["binary"] + 3 * totals["ternary"] + 4 * totals["quaternary"]
    return {"status": "COMPLETE PRIMARY PASS", "parameters": PARAMETERS,
            "source_sha256": SOURCE_HASH, "case_count": 125,
            "unresolved_cases": 0, "totals": totals, "ranges": checked, "cases": cases,
            "scope": "Audit of complete recorded exact traversal, not a new traversal execution"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", nargs="?", type=Path, default=ROOT / "verification" / "primary")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = audit(args.directory.resolve())
    if args.output:
        args.output.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({k: result[k] for k in ["status", "parameters", "source_sha256", "case_count", "unresolved_cases", "totals"]}, indent=2))


if __name__ == "__main__":
    main()

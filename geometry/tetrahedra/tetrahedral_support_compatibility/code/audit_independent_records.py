#!/usr/bin/env python3
"""Validate the explicitly scoped independent executions at theta=1621/1000.

This checks completed log structure, parameter identity, exact tree-count
identities and agreement of native/GMP arithmetic on case 124. It does not
replace the mathematical proof or turn a partial traversal into a full one.
"""
from __future__ import annotations
import hashlib
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]/'verification'
FILES = [
    (0, False, "independent_1621_case0.log"),
    (42, False, "independent_1621_case42.log"),
    (84, False, "independent_1621_case84.log"),
    (124, False, "independent_1621_case124.log"),
    (124, True, "independent_1621_case124_gmp.log"),
]
HEADER = "INDEPENDENT: theta=1621/1000 total_depth=135527/65536 volume_cap=3525/1000 scale=2^20"
CAPS = "Rectangles: (621000,500380)/1000000 (500380,621000)/1000000 (583700,546340)/1000000 (546340,583700)/1000000 (546400,546400)/1000000"
ROW = re.compile(r"case=(\d+) nodes=(\d+) proof=(\d+) empty=(\d+) binary=(\d+) ternary=(\d+) defect=(\d+) depth=(\d+)")
SUMMARY = re.compile(r"PARTIAL INDEPENDENT RANGE VERIFIED: range=\[(\d+),(\d+)\) nodes=(\d+) proof=(\d+) empty=(\d+) binary=(\d+) ternary=(\d+) defect=(\d+) maxdepth=(\d+) seconds=([0-9.]+)")


def inspect(case: int, gmp: bool, filename: str) -> dict:
    path = ROOT / filename
    raw = path.read_bytes()
    lines = raw.decode().splitlines()
    assert len(lines) == 5, (filename, "Unexpected/incomplete log length")
    assert lines[0] == HEADER, (filename, "Incorrect parameters")
    expected_arithmetic = ("Arithmetic: GMP arbitrary-precision integers" if gmp
                           else "Arithmetic: signed 128-bit integers")
    assert lines[1] == expected_arithmetic, (filename, "Incorrect arithmetic")
    assert lines[2] == CAPS, (filename, "Incorrect cap cover")
    match = ROW.fullmatch(lines[3])
    assert match, (filename, "Missing completed per-case record")
    index, nodes, proof, empty, binary, ternary, defect, depth = map(int, match.groups())
    assert index == case
    assert nodes == 1 + 2*binary + 3*ternary
    assert nodes == proof + empty + binary + ternary
    assert 0 <= defect <= proof and depth <= 90
    summary = SUMMARY.fullmatch(lines[4])
    assert summary, (filename, "Missing successful range completion")
    values = list(map(int, summary.groups()[:-1]))
    assert values == [case, case+1, nodes, proof, empty, binary, ternary, defect, depth]
    return {
        "file": filename,
        "sha256": hashlib.sha256(raw).hexdigest(),
        "arithmetic": "GMP" if gmp else "signed128",
        "case": case,
        "nodes": nodes,
        "proof": proof,
        "empty": empty,
        "binary": binary,
        "ternary": ternary,
        "defect": defect,
        "maxdepth": depth,
        "seconds_display_only": summary.groups()[-1],
    }


def main() -> None:
    records = [inspect(*spec) for spec in FILES]
    native124, gmp124 = records[-2:]
    for key in ("case", "nodes", "proof", "empty", "binary", "ternary", "defect", "maxdepth"):
        assert native124[key] == gmp124[key], ("Native/GMP mismatch", key)
    source = Path(__file__).resolve().parent / 'verify_independent.cpp'
    report = {
        "status": "ALL SCOPED INDEPENDENT RECORDS VERIFIED",
        "scope": "Four complete single-case traversals, plus an arbitrary-precision replay of case 124; not a full 125-case proof",
        "complete_case_set": [0, 42, 84, 124],
        "full_125_case_coverage": False,
        "source": source.name,
        "source_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
        "native_gmp_case124_tree_counts_agree": True,
        "records": records,
    }
    out = ROOT / "independent_1621_summary.json"
    out.write_text(json.dumps(report, indent=2)+"\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()

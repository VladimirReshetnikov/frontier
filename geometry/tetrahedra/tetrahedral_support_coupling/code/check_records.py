#!/usr/bin/env python3
"""Check completeness, accounting and provenance of a primary execution.

This validates execution records. It does not replace rerunning the C++
inequality verifier. A missing case, failed range or truncated log fails.
"""
from pathlib import Path
import hashlib
import json
import re
import sys

ROOT = Path(__file__).resolve().parent.parent
CASE = re.compile(r"^pattern (\d+) nodes=(\d+) total=(\d+) defectleaves=(\d+)$", re.M)
PASS = re.compile(
    r"^PASS cases\[(\d+),(\d+)\) nodes=(\d+) good=(\d+) empty=(\d+) "
    r"binary=(\d+) ternary=(\d+) quaternary=(\d+) defectleaves=(\d+) "
    r"maxdepth=(\d+) seconds=([0-9.]+)$", re.M)
NAMES = ["start", "end", "nodes", "good", "empty", "binary", "ternary", "quaternary", "defectleaves", "maxdepth"]
HEADER = (
    "gapdepth 16929/8192 kappa=16929/16929 defect=464172/1000000\n"
    "theta 163/100 D 16929/8192 R<=35307/10000 Q=2^20 Cover"
    " (630000,506263)/1000000 (506263,630000)/1000000"
    " (591750,553359)/1000000 (553359,591750)/1000000"
    " (553500,553500)/1000000\n")


def main():
    logs = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else ROOT / "verification" / "primary"
    manifest = json.loads((logs / "run_manifest.json").read_text())
    source_hash = hashlib.sha256((ROOT / "code" / "verify_contacts.cpp").read_bytes()).hexdigest()
    assert source_hash == manifest["source_sha256"]
    assert manifest["parameters"] == ["163", "100", "16929", "8192", "16929"]
    expected_ranges = [(j, min(j + 14, 125)) for j in range(0, 125, 14)]
    assert [tuple(x) for x in manifest["ranges"]] == expected_ranges
    assert len(manifest["results"]) == len(expected_ranges)
    summaries = []
    cases = []
    for rec, (a, b) in zip(sorted(manifest["results"], key=lambda x: x["start"]), expected_ranges):
        assert (rec["start"], rec["end"], rec["returncode"]) == (a, b, 0)
        path = logs / rec["log"]
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        assert digest == rec["sha256"]
        text = path.read_text()
        assert text.startswith(HEADER), path.name
        assert not any(s in text for s in ["FAIL", "NODECAP", "Assertion", "Segmentation"])
        passes = list(PASS.finditer(text))
        assert len(passes) == 1, (path.name, "missing or duplicate completion")
        groups = passes[0].groups()
        summary = dict(zip(NAMES, map(int, groups[:10])))
        summary["seconds"] = float(groups[10])
        summary["file"] = path.name
        summary["sha256"] = digest
        assert (summary["start"], summary["end"]) == (a, b)
        assert text[passes[0].end():].strip() == ""
        found = [tuple(map(int, m.groups())) for m in CASE.finditer(text)]
        assert [c[0] for c in found] == list(range(a, b))
        total = 0
        last_defect = 0
        for case, nodes, cumulative, defect in found:
            assert nodes > 0 and defect >= last_defect
            total += nodes
            assert cumulative == total
            cases.append({"case": case, "nodes": nodes, "defectleaves": defect - last_defect})
            last_defect = defect
        assert total == summary["nodes"] and last_defect == summary["defectleaves"]
        assert summary["nodes"] == summary["good"] + summary["empty"] + summary["binary"] + summary["ternary"] + summary["quaternary"]
        assert summary["nodes"] == b - a + 2 * summary["binary"] + 3 * summary["ternary"] + 4 * summary["quaternary"]
        assert 0 <= summary["defectleaves"] <= summary["good"]
        assert summary["maxdepth"] < 90
        summaries.append(summary)
    assert sorted(c["case"] for c in cases) == list(range(125))
    assert len(cases) == 125
    totals = {k: sum(r[k] for r in summaries) for k in NAMES[2:9]}
    totals["maxdepth"] = max(r["maxdepth"] for r in summaries)
    assert totals["nodes"] == 125 + 2 * totals["binary"] + 3 * totals["ternary"] + 4 * totals["quaternary"]
    assert totals["nodes"] == sum(totals[k] for k in ["good", "empty", "binary", "ternary", "quaternary"])
    # Independently recorded pre-optimization cases must agree exactly.
    by_case = {c["case"]: c for c in cases}
    assert by_case[42]["nodes"] == 63213
    assert by_case[124]["nodes"] == 27717
    output = {"status": "COMPLETE PRIMARY PASS", "case_count": 125,
              "covered_cases": [0, 124], "unresolved_cases": 0,
              "source_sha256": source_hash, "totals": totals,
              "ranges": summaries, "cases": sorted(cases, key=lambda c: c["case"]),
              "scope": "Complete primary finite contact domain; not a proof-assistant formalization."}
    (logs / "summary.json").write_text(json.dumps(output, indent=2) + "\n")
    print("COMPLETE PRIMARY PASS: 125/125 cases, zero unresolved leaves")
    print(json.dumps(totals, indent=2))
    print("Source SHA256:", source_hash)


if __name__ == "__main__":
    main()

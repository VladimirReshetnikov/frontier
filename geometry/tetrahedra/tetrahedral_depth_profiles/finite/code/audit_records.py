#!/usr/bin/env python3
"""Independent fail-closed audit of the 125 primary finite execution records.

This reads logs and a run manifest. It does not execute a finite traversal.
Headers, exact parameters, source and log hashes, coverage, successful exit
codes, and both tree-accounting identities must all pass.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
from pathlib import Path
import hashlib
import json
import re

AUDITED_SOURCE_HASHES = {
    "2bba2e7cb83400ba669f7ee3ed1ca949794e2d75d2911e2c311c6589c38baa9b": "inherited primary",
    "a875299d28a8a5fd6ebd6e7fb79a0805e6309779bdc03ad02d9b82fc04ddad01": "expanded multiplier array",
    "5c93ff1ff9ad3c61b880094deb7a4962cedebe095cc0f48893b65809935d430c": "late expanded multipliers",
}
ROOT = Path(__file__).resolve().parent.parent


def require(condition, message):
    if not condition:
        raise ValueError(message)


def ceil(x):
    x = F(x)
    return -(-x.numerator // x.denominator)


def expected_constants(parameters):
    tn, td, dn, dd, gn = parameters
    require(gn == dn, "This finite-alternative record audit requires GN=DN")
    require(0 < td and 0 < dd and (1 << 20) % dd == 0, "Invalid parameter denominators")
    theta, D = F(tn, td), F(dn, dd)
    require(1 < theta and 2 <= D < 3, "Invalid finite parameter range")
    rn = 30000
    while F(rn, 10000)**3 < 27 * theta:
        rn += 1
    cn = ceil(10**6 * (F(rn, 10000) - 1 - D))
    largest = ceil(10**6 * (theta - 1))
    root = 0
    while F(20000 + root, 20000)**2 < theta:
        root += 1
    central = 100 * root
    require(0 <= central <= largest, "Invalid cap constructor interval")
    rectangles = [None] * 5
    for j in range(2):
        low = central + (largest - central) * j // 2
        high = central + ceil(F((largest - central) * (j + 1), 2))
        cap = largest
        for n in range(1, 1000):
            t = F(n, 1000)
            upper = (theta / (1 + t * F(low, 10**6)) - 1) / (1 - t)
            cap = min(cap, ceil(10**6 * upper))
        idx = 2 * (1 - j)
        rectangles[idx] = [high, cap]
        rectangles[idx + 1] = [cap, high]
    rectangles[4] = [central, central]
    return rn, cn, rectangles


def audit(directory, source, parameters):
    require(source.is_file(), "Primary source file is missing")
    source_hash = hashlib.sha256(source.read_bytes()).hexdigest()
    require(source_hash in AUDITED_SOURCE_HASHES, "Source is outside the independently audited source family")
    manifest_path = directory / "run_manifest.json"
    manifest_bytes = manifest_path.read_bytes()
    manifest = json.loads(manifest_bytes)
    require(manifest.get("status") == "PASS", "Full run is not complete with PASS status")
    require(manifest.get("source_sha256") == source_hash, "Source hash differs from run manifest")
    require([int(x) for x in manifest.get("parameters", [])] == parameters, "Manifest parameters disagree")
    expected_ranges = [[i, i + 1] for i in range(125)]
    require(manifest.get("ranges") == expected_ranges, "Manifest does not declare exactly all 125 roots")
    command = manifest.get("compiler_command", [])
    require(isinstance(command, list) and command, "Missing compiler command")
    require(not any("NDEBUG" in str(x) for x in command), "Assertions were disabled in compiler command")
    require(bool(manifest.get("compiler_version")), "Missing compiler version record")
    results = manifest.get("results", [])
    require(len(results) == 125, "Expected 125 completed individual case records")
    results = sorted(results, key=lambda r: r["start"])
    require([[r["start"], r["end"]] for r in results] == expected_ranges,
            "Case result ranges are incomplete, duplicated, or overlap")
    tn, td, dn, dd, gn = parameters
    rn, cn, rects = expected_constants(parameters)
    header1 = f"gapdepth {gn}/{dd} kappa={dn}/{gn} defect={cn}/1000000"
    header2 = (f"theta {tn}/{td} D {dn}/{dd} R<={rn}/10000 Q=2^20 Cover" +
               "".join(f" ({a},{b})/1000000" for a, b in rects))
    pattern_re = re.compile(r"pattern (\d+) nodes=(\d+) total=(\d+) defectleaves=(\d+)")
    pass_re = re.compile(
        r"PASS cases\[(\d+),(\d+)\) nodes=(\d+) good=(\d+) empty=(\d+) "
        r"binary=(\d+) ternary=(\d+) quaternary=(\d+) defectleaves=(\d+) "
        r"maxdepth=(\d+) seconds=([0-9]+\.[0-9]+)")
    names = ["nodes", "good", "empty", "binary", "ternary", "quaternary", "defectleaves", "maxdepth"]
    totals = {name: 0 for name in names}
    checked = []
    for i, record in enumerate(results):
        require(record.get("returncode") == 0, f"Case {i} did not return success")
        require(record.get("log") == f"case_{i:03}.log", f"Unexpected log path for case {i}")
        log_path = directory / record["log"]
        log_bytes = log_path.read_bytes()
        log_hash = hashlib.sha256(log_bytes).hexdigest()
        require(record.get("sha256") == log_hash, f"Log hash mismatch for case {i}")
        lines = log_bytes.decode("utf-8").splitlines()
        require(len(lines) == 4, f"Case {i} has unexpected diagnostics or missing lines")
        require(lines[0] == header1 and lines[1] == header2, f"Header/cap mismatch in case {i}")
        pattern = pattern_re.fullmatch(lines[2])
        passed = pass_re.fullmatch(lines[3])
        require(pattern is not None and passed is not None, f"Missing complete PASS record in case {i}")
        pk, pn, pt, pd = map(int, pattern.groups())
        values = passed.groups()
        first, end = map(int, values[:2])
        counts = dict(zip(names, map(int, values[2:10])))
        require((pk, first, end) == (i, i, i + 1), f"Range mismatch inside case {i}")
        require(pn == pt == counts["nodes"] and pd == counts["defectleaves"],
                f"Pattern/PASS counter mismatch in case {i}")
        n, good, empty, binary, ternary, quaternary = (counts[k] for k in names[:6])
        require(n == good + empty + binary + ternary + quaternary,
                f"Node partition identity fails in case {i}")
        require(n == 1 + 2*binary + 3*ternary + 4*quaternary,
                f"Complete tree identity fails in case {i}")
        require(0 < n <= 20000000 and counts["maxdepth"] <= 90,
                f"Source resource bound violated in case {i}")
        require(0 <= counts["defectleaves"] <= good, f"Impossible defect leaf count in case {i}")
        for key in names:
            totals[key] = max(totals[key], counts[key]) if key == "maxdepth" else totals[key] + counts[key]
        checked.append({"case": i, "log_sha256": log_hash, **counts})
    require(totals["nodes"] == 125 + 2*totals["binary"] + 3*totals["ternary"] + 4*totals["quaternary"],
            "Full forest accounting fails")
    require(totals["nodes"] == sum(totals[k] for k in ["good", "empty", "binary", "ternary", "quaternary"]),
            "Full forest node partition fails")
    Rhat = F(ceil(F(rn, 10000)*(1 << 20)), 1 << 20)
    return {
        "status": "PASS", "scope": "Independent complete record/source audit; this command does not rerun the finite forest.",
        "source_sha256": source_hash, "source_family": AUDITED_SOURCE_HASHES[source_hash],
        "manifest_sha256": hashlib.sha256(manifest_bytes).hexdigest(),
        "parameters": parameters, "all_125_roots_verified": True, "unresolved_cases": 0,
        "finite_alternative": {"theta": str(F(tn, td)), "D": str(F(dn, dd)),
             "R": str(F(rn, 10000)), "Rhat": str(Rhat), "tau": str(Rhat**3/27),
             "C": str(F(cn, 10**6)), "cap_rectangles_over_1000000": rects},
        "totals": totals, "cases": checked,
    }


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, nargs="?", default=ROOT / "verification" / "primary")
    parser.add_argument("--source", type=Path, default=ROOT / "code" / "verify_contacts.cpp")
    parser.add_argument("--parameters", type=int, nargs=5, default=[41, 25, 16928, 8192, 16928])
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = audit(args.directory, args.source, args.parameters)
    full = json.dumps(result, indent=2) + "\n"
    if args.output:
        args.output.write_text(full)
    summary = {k: v for k, v in result.items() if k != "cases"}
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()

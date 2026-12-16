#!/usr/bin/env python3
"""Exact constants and completed independent-record checks for theta=81/50."""
from fractions import Fraction as F
from pathlib import Path
import argparse
import hashlib
import json
import re

ROOT = Path(__file__).resolve().parents[1] / "verification"


def constants():
    theta = F(81, 50)
    depth = F(16939, 8192)
    epsilon = depth - 2
    volume_cap = F(881, 250)
    assert 0 < epsilon <= F(9, 100)
    gap_margin = 2 * (1 - epsilon) ** 3 - theta
    volume_margin = volume_cap ** 3 - 27 * theta
    assert gap_margin > 0 and volume_margin > 0
    breakpoints = [F(341, 625), F(1457, 2500)]
    weights = [F(1, 2), F(643, 1000)]
    caps = [F(545569, 1000000), F(499732, 1000000)]
    exact_caps = []
    for b, weight, cap in zip(breakpoints, weights, caps):
        exact = (theta / (1 + weight * b) - 1) / (1 - weight)
        assert 0 < exact <= cap
        assert (1 + weight * b) * (1 + (1 - weight) * cap) >= theta
        exact_caps.append(exact)
    # Reconstruct the primary signed-128 acceptance bound.
    q = 1 << 22
    s = 6 * q
    d = 16939 * (q // 8192)
    m = 6 * (q + d)
    dmax = max(50 * 2 * m**3, 81 * s**3)
    v = 3 * 1000 * dmax
    threshold = (3524 * q - 1000 * (q + d)) * s**3
    a = 2 * 1000 * q * s * m**2 + threshold
    b = 4 * 1000 * d * m * s**2
    dbmax = max(a, b)
    coeffmax = v + 16 * 50 * 1000 * m * s**2
    intermediate_bound = 16 * 50 * dbmax + 3 * d * v + 3 * d * coeffmax
    assert intermediate_bound < 2**123 < 2**127
    return {
        "theta": str(theta), "depth_sum": str(depth),
        "epsilon": str(epsilon), "volume_cap": str(volume_cap),
        "depth_gap_margin": str(gap_margin),
        "volume_cube_margin": str(volume_margin),
        "defect_threshold": str(volume_cap - 1 - depth),
        "breakpoints": list(map(str, breakpoints)),
        "mixing_weights": list(map(str, weights)),
        "exact_smaller_caps": list(map(str, exact_caps)),
        "outward_smaller_caps": list(map(str, caps)),
        "primary_intermediate_bound": str(intermediate_bound),
        "primary_intermediate_bits": intermediate_bound.bit_length(),
    }


PATTERN = re.compile(
    r"^case=(\d+) nodes=(\d+) proof=(\d+) empty=(\d+) "
    r"binary=(\d+) ternary=(\d+) defect=(\d+) depth=(\d+)$", re.M)
KEYS = ["case", "nodes", "proof", "empty", "binary", "ternary", "defect", "depth"]


def parse_log(filename, first, end):
    text = (ROOT / filename).read_text()
    rows = [dict(zip(KEYS, map(int, match))) for match in PATTERN.findall(text)]
    assert [row["case"] for row in rows] == list(range(first, end)), filename
    assert f"range=[{first},{end})" in text, filename
    assert "RANGE VERIFIED" in text or "CERTIFICATE VERIFIED" in text, filename
    for row in rows:
        n, p, e, b, t = (row[key] for key in ["nodes", "proof", "empty", "binary", "ternary"])
        assert n == 1 + 2*b + 3*t == p + e + b + t
        assert row["defect"] <= row["proof"]
    return rows


def records():
    cases = []
    for filename, first, end in [
        ("independent_162_cases_0_41.log", 0, 42),
        ("independent_162_cases_42_83.log", 42, 84),
        ("independent_162_cases_84_124.log", 84, 125),
    ]:
        cases.extend(parse_log(filename, first, end))
    assert [row["case"] for row in cases] == list(range(125))
    totals = {key: sum(row[key] for row in cases)
              for key in ["nodes", "proof", "empty", "binary", "ternary", "defect"]}
    totals["maximum_depth"] = max(row["depth"] for row in cases)
    assert totals["nodes"] == 125 + 2*totals["binary"] + 3*totals["ternary"]
    assert totals["nodes"] == sum(totals[key] for key in ["proof", "empty", "binary", "ternary"])
    gmp = parse_log("independent_162_case31_gmp.log", 31, 32)[0]
    standalone = parse_log("independent_162_case31.log", 31, 32)[0]
    assert gmp == standalone == cases[31]
    return {"complete_cases": 125, "totals": totals,
            "gmp_case31_agrees": True, "cases": cases}


def primary_records():
    all_cases = []
    totals = {key: 0 for key in ["nodes", "good", "empty", "binary", "ternary", "defectleaves"]}
    maximum_depth = 0
    summary = re.compile(r"PASS cases\[(\d+),(\d+)\) nodes=(\d+) good=(\d+) empty=(\d+) binary=(\d+) ternary=(\d+) defectleaves=(\d+) maxdepth=(\d+) seconds=([0-9.]+)")
    for filename, first, end in [
        ("verify_162_part0.txt", 0, 42),
        ("verify_162_part1.txt", 42, 84),
        ("verify_162_part2.txt", 84, 125),
    ]:
        text = (ROOT / filename).read_text()
        assert "theta 81/50 D 16939/8192 R<=3524/1000 Q=2^22" in text
        rows = re.findall(r"^pattern (\d+) nodes=(\d+) total=(\d+) defectleaves=(\d+)$", text, re.M)
        rows = [tuple(map(int, row)) for row in rows]
        assert [row[0] for row in rows] == list(range(first, end)), filename
        match = summary.search(text)
        assert match, filename
        a, b, n, good, empty, binary, ternary, defect, depth = map(int, match.groups()[:-1])
        assert (a,b) == (first,end)
        assert n == (end-first)+2*binary+3*ternary == good+empty+binary+ternary
        assert defect <= good
        running = 0
        for case, count, cumulative, defect_cumulative in rows:
            running += count
            assert running == cumulative
        assert running == n and rows[-1][3] == defect
        all_cases.extend(row[0] for row in rows)
        for key,value in zip(totals, [n,good,empty,binary,ternary,defect]):
            totals[key] += value
        maximum_depth = max(maximum_depth, depth)
    assert all_cases == list(range(125))
    assert totals["nodes"] == 125+2*totals["binary"]+3*totals["ternary"]
    assert totals["nodes"] == sum(totals[k] for k in ["good","empty","binary","ternary"])
    totals["maximum_depth"] = maximum_depth
    return {"complete_cases":125, "totals":totals,
            "defect_count_meaning":"Leaves certified with a positive defect multiplier; not a necessity count."}


def source_identity():
    code = ROOT.parent / "code"
    receipt = json.loads((ROOT / "source_equivalence.json").read_text())
    original = (code / "verify_chambers_parameterized.cpp").read_bytes()
    final = (code / "verify_162.cpp").read_bytes()
    assert hashlib.sha256(original).hexdigest() == receipt["original_sha256"]
    assert hashlib.sha256(final).hexdigest() == receipt["final_sha256"]
    def engine(raw):
        text=raw.decode()
        return text[text.index("I fl("):text.index("int main(")]
    assert engine(original) == engine(final)
    intermediate_original=(code/"verify_intermediate_parameterized.cpp").read_bytes()
    intermediate_final=(code/"verify_intermediate.cpp").read_bytes()
    assert engine(intermediate_original) == engine(intermediate_final)
    return {"main_proof_engine_identical":True,
            "intermediate_proof_engine_identical":True,
            "main_final_sha256":hashlib.sha256(final).hexdigest()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--constants-only", action="store_true")
    args = parser.parse_args()
    result = {"constants": constants()}
    if not args.constants_only:
        result["independent_proof"] = records()
        result["primary_proof"] = primary_records()
        result["source_identity"] = source_identity()
    print(json.dumps(result, indent=2))

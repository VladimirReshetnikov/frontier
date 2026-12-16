#!/usr/bin/env python3
"""Independent exact audit of the final 729-case theta=13/8 forest.

This program checks the mathematical constants and the complete successful
execution record. It does not replace execution of the C++ polynomial proof
predicates or constitute a proof-assistant formalization.

The default requires all 729 completed logs. --constants-only performs no
record check and makes no assertion that the forest has completed.
"""
from fractions import Fraction as F
from pathlib import Path
import argparse
import hashlib
import json
import re

HERE = Path(__file__).resolve().parent
WORKSPACE_PROOF = HERE.parent / "research_computation"
PRIMARY_SHA256 = "70f6b4f4c653c81531a76d3bfc44e8c6a4c865b8b01cbc1d6f4018a8109006c5"
FROZEN_SHA256 = "41c507db84e9b7ee3790174e9538952c39e386ed9a3a4a84cc138ac2b70316c8"
CAP_SCALE = 1_000_000
CAPS = [(625000, 468499), (468499, 625000),
        (606150, 502966), (502966, 606150),
        (587300, 528658), (528658, 587300),
        (568450, 549420), (549420, 568450),
        (549600, 549600)]
PARAMETERS = "theta 13/8 D 16934/8192 R<=3528/1000 Q=2^22"
EXPECTED_HEADER = PARAMETERS + " Cover" + "".join(
    f" ({a},{b})/1000000" for a, b in CAPS)
CASE_RE = re.compile(
    r"pattern (\d+) nodes=(\d+) total=(\d+) defectleaves=(\d+)")
SUMMARY_RE = re.compile(
    r"PASS cases\[(\d+),(\d+)\) nodes=(\d+) good=(\d+) empty=(\d+) "
    r"binary=(\d+) ternary=(\d+) defectleaves=(\d+) maxdepth=(\d+) "
    r"seconds=([0-9]+\.[0-9]+)")


def exact_constants():
    theta = F(13, 8)
    e = F(550, 8192)
    D = 2+e
    R = F(3528, 1000)
    assert D == F(16934, 8192)
    assert 0 < e < F(9, 100)

    # Independent integer-coefficient expansion, evaluated by Horner's rule.
    gamma = F(0)
    for coefficient in (112, -3200, 33000, -153750, 303750, -281250, 93750):
        gamma = gamma*e+coefficient
    gamma /= 46875
    q = F(2, 25)*e*e
    h = e-q
    assert gamma == 2*(1-h*(3+q)**2/3+h*h*(3+q)-h**3)
    assert gamma > theta
    assert R**3 > 27*theta

    # Cover the larger excursion from largest to smallest outer bin.
    bins = [(606150, 625000, F(371, 500), 468499),
            (587300, 606150, F(321, 500), 502966),
            (568450, 587300, F(283, 500), 528658),
            (549600, 568450, F(1, 2), 549420)]
    assert F(bins[0][1], CAP_SCALE) == theta-1
    witnesses = []
    for position, (low, high, weight, small) in enumerate(bins):
        assert low < high and 0 < weight < 1
        if position:
            assert high == bins[position-1][0]
        product = (1+weight*F(low, CAP_SCALE)) * (
            1+(1-weight)*F(small, CAP_SCALE))
        assert product >= theta
        assert CAPS[2*position] == (high, small)
        assert CAPS[2*position+1] == (small, high)
        witnesses.append({"large_lower": low, "large_upper": high,
                          "weight": str(weight), "small_upper": small,
                          "mixing_product_surplus": str(product-theta)})
    assert bins[-1][0] == 549600
    central_surplus = (1+F(549600, 2*CAP_SCALE))**2-theta
    assert central_surplus >= 0 and CAPS[-1] == (549600, 549600)

    # The matchings are explicitly enumerated to check all six edge roles.
    matchings = [((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))]
    assert sorted(edge for matching in matchings for edge in matching) == [
        (0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    digit_triples = set()
    for number in range(729):
        digits = (number % 9, (number//9) % 9, number//81)
        assert all(0 <= d < 9 for d in digits)
        assert digits[0]+9*digits[1]+81*digits[2] == number
        digit_triples.add(digits)
    assert len(digit_triples) == 9**3 == 729

    Q = 1 << 22
    S = 6*Q
    assert (Q*D).denominator == 1
    # This conservative bound was independently derived in the source audit.
    # It includes all partial sums of the cheap and exact affine comparisons.
    arithmetic_bound = 81_203_000*Q*S**3
    assert arithmetic_bound < 2**123 < 2**127
    return {
        "theta": str(theta), "D": str(D), "e": str(e),
        "Gamma": str(gamma), "depth_gap_surplus": str(gamma-theta),
        "R": str(R), "volume_cube_surplus": str(R**3-27*theta),
        "Q": Q, "S": S, "cap_denominator": CAP_SCALE,
        "nine_cap_rectangles": CAPS, "outer_bin_witnesses": witnesses,
        "central_square_surplus": str(central_surplus),
        "cap_cases": 729,
        "signed128_partial_sum_bound": str(arithmetic_bound),
        "signed128_partial_sum_bound_bits": arithmetic_bound.bit_length(),
    }


def source_checks(source, frozen_source):
    data = source.read_bytes()
    digest = hashlib.sha256(data).hexdigest()
    assert digest == PRIMARY_SHA256, "Historical primary source differs from independently audited source"
    frozen_data = frozen_source.read_bytes()
    frozen_digest = hashlib.sha256(frozen_data).hexdigest()
    assert frozen_digest == FROZEN_SHA256, "Frozen source differs from independently audited release"
    def engine(value):
        return value[value.index(b"I fl("):value.index(b"\nint main(")+1]
    def layout(value):
        return value[value.index(b"struct Box "):value.index(b"I fl(")]
    assert engine(data) == engine(frozen_data)
    assert layout(data) == layout(frozen_data)
    hashes = {source.name: digest, frozen_source.name: frozen_digest,
              Path(__file__).name: hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    equivalence = {"proof_engine_byte_identical": True,
                   "data_layout_byte_identical": True,
                   "proof_engine_sha256": hashlib.sha256(engine(data)).hexdigest(),
                   "historical_arguments": ["begin", "end", "13", "8", "16934", "8192"],
                   "frozen_arguments": ["begin", "end"]}
    return hashes, equivalence


def one_case(path, expected_case):
    data = path.read_bytes()
    lines = data.decode("ascii").splitlines()
    # Unchanged primary source emits exactly a header, one case line, and PASS.
    assert len(lines) == 3, f"Unexpected or incomplete log structure: {path.name}"
    assert lines[0] == EXPECTED_HEADER, f"Wrong parameters or cap table: {path.name}"
    case_line = CASE_RE.fullmatch(lines[1])
    summary = SUMMARY_RE.fullmatch(lines[2])
    assert case_line and summary, f"Missing unique complete PASS: {path.name}"
    first, last, nodes, good, empty, binary, ternary, defect, depth = map(
        int, summary.groups()[:-1])
    seconds = F(summary.group(10))
    assert (first, last) == (expected_case, expected_case+1)
    assert nodes >= 1 and min(good, empty, binary, ternary, defect, depth) >= 0
    assert nodes == 1+2*binary+3*ternary
    assert nodes == good+empty+binary+ternary
    assert good+empty >= 1 and defect <= good and depth <= 90
    assert tuple(map(int, case_line.groups())) == (expected_case, nodes, nodes, defect)
    assert seconds >= 0
    return {"case": expected_case, "nodes": nodes, "good": good,
            "empty": empty, "binary": binary, "ternary": ternary,
            "defect": defect, "maximum_depth": depth,
            "seconds": summary.group(10),
            "sha256": hashlib.sha256(data).hexdigest()}


def complete_records(log_directory):
    expected = {f"cap9_case{case:03d}.log" for case in range(729)}
    actual = {path.name for path in log_directory.glob("cap9_case*.log")}
    assert actual == expected, {
        "missing": sorted(expected-actual), "unexpected": sorted(actual-expected)}
    records = [one_case(log_directory / f"cap9_case{case:03d}.log", case)
               for case in range(729)]
    assert [record["case"] for record in records] == list(range(729))
    totals = {key: sum(record[key] for record in records)
              for key in ("nodes", "good", "empty", "binary", "ternary", "defect")}
    assert totals["nodes"] == 729+2*totals["binary"]+3*totals["ternary"]
    assert totals["nodes"] == sum(totals[key] for key in ("good", "empty", "binary", "ternary"))
    return {"roots": 729, "first_case": 0, "last_case": 728,
            "missing_cases": [], "unresolved_roots": 0,
            "counter_meanings": {
                "good": "Accepted leaves, including empty row polygons",
                "empty": "Depth-contraction rejection leaves",
                "defect": "Nonempty accepted leaves whose selected surviving candidate uses a positive defect multiplier",
            },
            "totals": totals,
            "maximum_depth": max(record["maximum_depth"] for record in records),
            "sum_of_recorded_case_elapsed_seconds": str(sum(F(record["seconds"]) for record in records)),
            "records": records}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--log-dir", type=Path,
                        default=WORKSPACE_PROOF / "hybrid_1625")
    parser.add_argument("--source", type=Path,
                        default=WORKSPACE_PROOF / "verify_fine_fast.cpp")
    parser.add_argument("--frozen-source", type=Path,
                        default=WORKSPACE_PROOF / "verify_main_13_8.cpp")
    parser.add_argument("--representative-log", type=Path)
    parser.add_argument("--constants-only", action="store_true")
    args = parser.parse_args()
    hashes, equivalence = source_checks(args.source, args.frozen_source)
    result = {"constants": exact_constants(), "source_sha256": hashes,
              "source_equivalence": equivalence}
    if args.constants_only:
        result["status"] = "PASS: constants and source identity; complete records not examined"
    else:
        result["forest"] = complete_records(args.log_dir)
        result["status"] = "PASS: all 729 exact-case records, parameters, caps, coverage, tree identities, and source identity"
    if args.representative_log:
        representative = one_case(args.representative_log, 0)
        historical = one_case(args.log_dir / "cap9_case000.log", 0)
        for key in ("case", "nodes", "good", "empty", "binary", "ternary", "defect", "maximum_depth"):
            assert representative[key] == historical[key]
        result["frozen_representative_case_zero"] = representative
        result["frozen_representative_case_zero"]["matches_historical_counts"] = True
    result["scope"] = "Record and arithmetic audit; C++ acceptance predicates must still be executed"
    print(json.dumps(result, indent=2))

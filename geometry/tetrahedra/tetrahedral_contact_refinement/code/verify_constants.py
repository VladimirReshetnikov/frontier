#!/usr/bin/env python3
"""Exact constants and consistency of the completed verification records.

This small audit does NOT replace either complete finite verifier. It checks
the rational comparisons used for the five-rectangle cover, then independently
parses all 125 cases in the two recorded executions and compares their counts.
Decimal output is for display only. Standard Python 3 library only.
"""
from decimal import Decimal, localcontext
from fractions import Fraction as F
from pathlib import Path
import json
import re

ROOT = Path(__file__).resolve().parents[1]
RECORDS = ROOT / "verification"


def check(condition, message):
    if not condition:
        raise RuntimeError(message)


def cube_root_fraction(x):
    x = F(x)
    with localcontext() as ctx:
        ctx.prec = 75
        d = Decimal(x.numerator) / Decimal(x.denominator)
        y = Decimal(1)
        for _ in range(100):
            nxt = (2 * y + d / (y * y)) / 3
            if nxt == y:
                return +nxt
            y = nxt
        return +y


theta = F(31, 20)
e = F(2, 25)
kappa = F(25, 26)
epsilon = F(1, 78)
gap_threshold = 2 * (1 - e) ** 3
check(gap_threshold == F(24334, 15625) > theta, "Depth gap margin")
check(2 / (2 + e) == kappa, "Normalization factor")
check((1 - kappa) / 3 == epsilon, "Interpolation margin")
check(6 * epsilon == F(1, 13), "Strengthened depth cap")
check(theta - 1 == F(11, 20), "Individual excursion cap")

# At M>1/2, t=11/20 on M forces m<220/459.
middle_cap = (theta / (1 + F(11, 20) * F(1, 2)) - 1) / F(9, 20)
# At M>21/40, t=2/3 on M forces m<4/9.
outer_cap = (theta / (1 + F(2, 3) * F(21, 40)) - 1) / F(1, 3)
check(middle_cap == F(220, 459) < F(11983, 25000), "Middle rectangle")
check(outer_cap == F(4, 9) < F(22223, 50000), "Outer rectangle")
rectangles = [
    (F(11, 20), F(22223, 50000)),
    (F(22223, 50000), F(11, 20)),
    (F(21, 40), F(11983, 25000)),
    (F(11983, 25000), F(21, 40)),
    (F(1, 2), F(1, 2)),
]
check(len(rectangles) ** 3 == 125, "Case count")
check({int(z * 50000) for r in rectangles for z in r}
      == {27500, 22223, 26250, 23966, 25000}, "Cap numerators")
check(all((z * 50000).denominator == 1 for r in rectangles for z in r),
      "Exact common cap denominator")

# Primary log records cumulative node counts, plus aggregate leaf counts.
primary_text = (RECORDS / "primary_verification.log").read_text()
pattern_lines = re.findall(r"^Pattern (\d+) done nodes=(\d+)$", primary_text, re.M)
check([int(i) for i, _ in pattern_lines] == list(range(125)),
      "Primary log must contain every case exactly once")
primary = json.loads((RECORDS / "primary_counts.json").read_text())
cumulative = [int(n) for _, n in pattern_lines]
case_nodes = [n - (cumulative[i - 1] if i else 0)
              for i, n in enumerate(cumulative)]
check(primary["cumulative_nodes"] == cumulative, "Primary cumulative metadata")
check(primary["case_nodes"] == case_nodes, "Primary per-case metadata")
match = re.search(r"Nodes: (\d+) Proof leaves: (\d+) Empty leaves: (\d+)", primary_text)
check(match is not None, "Primary completion totals")
primary_totals = tuple(map(int, match.groups()))
check(primary_totals == (20401569, 10195203, 5644), "Primary exact totals")
check("ALL EXACT CHECKS PASSED" in primary_text or "FULL CERTIFICATE VERIFIED" in primary_text,
      "Primary success marker")
check(primary["completed_cases"] == 125 and primary["all_cases_verified"],
      "Primary completion metadata")
check(primary["threshold"] == {"numerator": 31, "denominator": 20},
      "Primary target metadata")
check((primary["nodes"], primary["proof_leaves"], primary["depth_infeasible_leaves"])
      == primary_totals, "Primary aggregate metadata")

# Independently parse the two disjoint complete ranges of the second checker.
case_pattern = re.compile(
    r"^case (\d+) nodes (\d+) proof (\d+) empty (\d+) depth (\d+) elapsed [0-9.]+$", re.M)
summary_pattern = re.compile(
    r"^VERIFIED theta 31/20 cases (\d+):(\d+) nodes (\d+) proof (\d+) empty (\d+) depth (\d+)$", re.M)
independent_cases = {}
for filename, expected_range in [
    ("independent_cases_0_62.txt", (0, 63)),
    ("independent_cases_63_124.txt", (63, 125)),
]:
    text = (RECORDS / filename).read_text()
    rows = [tuple(map(int, row)) for row in case_pattern.findall(text)]
    lo, hi = expected_range
    check([r[0] for r in rows] == list(range(lo, hi)), "Independent range coverage")
    summaries = summary_pattern.findall(text)
    check(len(summaries) == 1, "Unique independent completion summary")
    observed = tuple(map(int, summaries[0]))
    wanted = (lo, hi, sum(r[1] for r in rows), sum(r[2] for r in rows),
              sum(r[3] for r in rows), max(r[4] for r in rows))
    check(observed == wanted, "Independent range totals")
    for i, n, p, empty, depth in rows:
        check(i not in independent_cases, "Independent ranges must be disjoint")
        check(n == 2 * (p + empty) - 1, "Per-case binary tree identity")
        check(n == case_nodes[i], "Primary/independent per-case agreement")
        independent_cases[i] = dict(nodes=n, proof_leaves=p,
                                    empty_leaves=empty, maximum_depth=depth)
check(sorted(independent_cases) == list(range(125)), "Complete independent coverage")
independent = json.loads((RECORDS / "independent_summary.json").read_text())
check(independent["verified"] and independent["patterns"] == 125,
      "Independent success metadata")
check(independent["threshold"] == "31/20" and independent["scale_denominator"] == 2**24,
      "Independent arithmetic metadata")
for i, record in independent_cases.items():
    check(record == independent["cases"][str(i)], "Independent per-case metadata")
totals = tuple(sum(r[k] for r in independent_cases.values())
               for k in ("nodes", "proof_leaves", "empty_leaves"))
check(totals == primary_totals, "Agreement of complete totals")
check(totals == tuple(independent[k] for k in ("nodes", "proof_leaves", "empty_leaves")),
      "Independent aggregate metadata")
max_depth = max(r["maximum_depth"] for r in independent_cases.values())
check(max_depth == independent["maximum_depth"] == primary["maximum_depth"] == 30,
      "Maximum-depth agreement")
check(totals[0] == 2 * (totals[1] + totals[2]) - 125, "Complete forest identity")

# The arbitrary-precision run is explicitly ONE case, not a complete run.
gmp_text = (RECORDS / "gmp_case_31.txt").read_text()
gmp_rows = [tuple(map(int, r)) for r in case_pattern.findall(gmp_text)]
check(gmp_rows == [(31, 69691, 34814, 32, 25)], "GMP checkpoint scope and counts")
gmp_summary = [tuple(map(int, r)) for r in summary_pattern.findall(gmp_text)]
check(gmp_summary == [(31, 32, 69691, 34814, 32, 25)], "GMP completion summary")
gmp = independent["GMP_arbitrary_precision_case31"]
check(gmp["verified"] and {k: v for k, v in gmp.items() if k != "verified"}
      == independent_cases[31], "GMP/native checkpoint agreement")

with localcontext() as ctx:
    ctx.prec = 65
    endpoints = {
        "balanced_contacts": 9 * cube_root_fraction(F(7, 10)),
        "below_eight": 9 * cube_root_fraction(F(100, 149)),
        "weighted_cycles": 9 * cube_root_fraction(F(2, 3)),
        "new_bound": 9 * cube_root_fraction(F(20, 31)),
    }
    check(endpoints["new_bound"] < endpoints["weighted_cycles"]
          < endpoints["below_eight"] < endpoints["balanced_contacts"],
          "Endpoint ordering")
    gain = endpoints["weighted_cycles"] - endpoints["new_bound"]
    width_reduction = 100 * gain / (endpoints["weighted_cycles"] - Decimal("4.5"))
    displayed = {k: str(v) for k, v in endpoints.items()}
    displayed.update(absolute_gain=str(gain), interval_width_reduction_percent=str(width_reduction))

print(json.dumps({
    "status": "ALL CONSTANT AND RECORD CHECKS PASSED",
    "scope": "Exact constants and saved-record audit; rerun the C++ programs for the full finite proof.",
    "target": str(theta), "depth_gap_threshold": str(gap_threshold),
    "rectangles": [[str(x) for x in r] for r in rectangles],
    "verified_cases": 125, "all_per_case_node_counts_agree": True,
    "nodes": totals[0], "proof_leaves": totals[1], "empty_leaves": totals[2],
    "maximum_depth": max_depth, "gmp_case": 31,
    "decimal_displays": displayed,
}, indent=2))

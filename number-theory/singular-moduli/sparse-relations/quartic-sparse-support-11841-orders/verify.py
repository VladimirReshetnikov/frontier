"""Reconcile two independent modular evaluations with the class census."""
import argparse
import csv
import json
from pathlib import Path

parser = argparse.ArgumentParser()
parser.add_argument("series", nargs="?", default="primary.jsonl")
parser.add_argument("product", nargs="?", default="audit.jsonl")
args = parser.parse_args()
with Path("census.csv").open() as f:
    census = [{k: int(v) for k, v in row.items()} for row in csv.DictReader(f)]

assert [row["class_number"] for row in census] == list(range(6, 99, 4))
keys = ("orders", "roots", "checked", "quick", "translated",
        "translatedFallbacks", "translatedMinors", "exceptional", "small")
logs = [list(map(json.loads, Path(p).read_text().splitlines()))
        for p in (args.series, args.product)]
assert all(len(log) == 26 for log in logs)
assert [log[0]["evaluator"] for log in logs] == ["q series", "q product"]
assert {k: v for k, v in logs[0][0].items() if k != "evaluator"} == {
    k: v for k, v in logs[1][0].items() if k != "evaluator"}
reference = dict(zip(keys, [11841, 395534, 185926, 183773, 2150, 3, 92, 0, 0]))
for log in logs:
    for row, expected in zip(log[1:-1], census):
        h = expected["class_number"]
        n = expected["orders"]
        assert (row["h"], row["orders"]) == (h, n)
        assert row["roots"] == n * (h + 2) // 2 == expected["root_representatives"]
        assert row["checked"] == n * (h - 2) // 4 == expected["quartic_orbits_up_to_conjugacy"]
        assert row["quick"] == expected["original_dominance"]
        assert row["translated"] == expected["translated_dominance"]
        assert row["translatedFallbacks"] + row["exceptional"] == expected["finite_orbits"]
        assert row["translatedMinors"] + row["small"] == expected["small_minors"]
        assert row["checked"] == row["quick"] + row["translated"] + expected["finite_orbits"]
        assert row["failures"] == []
    assert log[-1]["totals"] == reference
    assert {k: sum(row[k] for row in log[1:-1]) for k in keys} == reference
print("Both full replays match the census: 11,841 orders; 395,534 root representatives;")
print("185,926 charts; 2,150 certified by a different translate; 92 residual minors.")

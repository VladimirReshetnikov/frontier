#!/usr/bin/env python3
"""Read-only audit of the supplied forest, plus fresh selected replay comparison.

This validates source identity, run-record coverage and accounting.  It does
not substitute for rerunning every arithmetic inequality in the full forest.
"""
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import json
import re
import subprocess

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "inherited/reflected_contact_hulls"
REPLAYS = HERE.parent / "verification/selected_replays"
P = SOURCE / "verification/primary"
manifest = json.loads((P / "run_manifest.json").read_text())
source_hash = sha256((SOURCE / "code/verify_contacts.cpp").read_bytes()).hexdigest()
assert source_hash == "2bba2e7cb83400ba669f7ee3ed1ca949794e2d75d2911e2c311c6589c38baa9b"
assert source_hash == manifest["source_sha256"]
assert manifest["source_sha256"] == source_hash
assert manifest["status"] == "PASS"
assert manifest["parameters"] == ["327", "200", "16922", "8192", "16922"]
assert manifest["ranges"] == [[i, i+1] for i in range(125)]
records = sorted(manifest["results"], key=lambda r: r["start"])
assert len(records) == 125

def primary_counts(text):
    lines = text.splitlines()
    assert len(lines) == 4
    assert lines[0] == "gapdepth 16922/8192 kappa=16922/16922 defect=468627/1000000"
    assert lines[1] == ("theta 327/200 D 16922/8192 R<=35343/10000 Q=2^20 Cover"
          " (635000,509546)/1000000 (509546,635000)/1000000"
          " (596200,557285)/1000000 (557285,596200)/1000000"
          " (557400,557400)/1000000")
    assert lines[2].startswith("pattern ")
    match = re.fullmatch(r"pattern (\d+) nodes=(\d+) total=(\d+) defectleaves=(\d+)", lines[2])
    assert match
    index, nodes, total, defectleaves = map(int, match.groups())
    assert nodes == total > 0
    last = lines[3]
    assert last.startswith(f"PASS cases[{index},{index+1}) ")
    counts = {k:int(v) for k,v in re.findall(r"(\w+)=(\d+)\b", last.split(" seconds=")[0])}
    assert counts["nodes"] == nodes
    assert counts["defectleaves"] == defectleaves
    assert counts["nodes"] == sum(counts[k] for k in ("good","empty","binary","ternary","quaternary"))
    assert counts["nodes"] == 1+2*counts["binary"]+3*counts["ternary"]+4*counts["quaternary"]
    assert 0 <= counts["defectleaves"] <= counts["good"]
    assert counts["maxdepth"] < 90
    return index, counts

totals = {}
depth = 0
for i, rec in enumerate(records):
    assert (rec["start"], rec["end"], rec["returncode"]) == (i,i+1,0)
    assert rec["log"] == f"case_{i:03d}.log"
    data = (P / rec["log"]).read_bytes()
    assert sha256(data).hexdigest() == rec["sha256"]
    index, counts = primary_counts(data.decode())
    assert index == i
    depth = max(depth, counts.pop("maxdepth"))
    for k,v in counts.items(): totals[k] = totals.get(k, 0) + v
assert totals["nodes"] == 125+2*totals["binary"]+3*totals["ternary"]+4*totals["quaternary"]
assert totals["nodes"] == 17679990
totals["maxdepth"] = depth

Q = 2**20
theta = Fraction(327, 200)
D = Fraction(8461,4096)
R = Fraction(35343,10000)
Rhat = Fraction(-(-(R*Q).numerator // (R*Q).denominator), Q)
tau = Rhat**3/27
C = Fraction(468627,1000000)
assert R**3 > 27*theta
assert (R-Fraction(1,10000))**3 < 27*theta
assert Rhat == Fraction(3705983,1048576)
assert tau == Fraction(50899119362977097087,31128880624384868352)
assert C > R-1-D
assert tau > theta

rectangles = [(635000,509546),(509546,635000),(596200,557285),
              (557285,596200),(557400,557400)]
H = 1000000
for lo, hi, certified_cap in [(596200,635000,509546),(557400,596200,557285)]:
    cap = Fraction(certified_cap,H)
    best = min((theta/(1+Fraction(n,1000)*Fraction(lo,H))-1)/(1-Fraction(n,1000)) for n in range(1,1000))
    assert best <= cap < best+Fraction(1,H)
assert (1+Fraction(557400,H)/2)**2 >= theta
assert Fraction(635000,H) == theta-1

replays = []
for i in (42,124):
    local = REPLAYS / f"primary_case{i:03d}.log"
    if local.exists() and "PASS cases[" in local.read_text():
        current = primary_counts(local.read_text())
        original = primary_counts((P/f"case_{i:03d}.log").read_text())
        assert current == original
        replays.append({"engine":"primary","case":i,"all_recorded_counters_match":True,
                        "log":local.name,"sha256":sha256(local.read_bytes()).hexdigest()})

local = REPLAYS / "independent_case124.log"
if local.exists() and "PARTIAL INDEPENDENT PASS" in local.read_text():
    old = (SOURCE/"verification/independent/case124_native.log").read_text()
    def without_timing(s): return s.split(" seconds=")[0]
    assert without_timing(local.read_text()) == without_timing(old)
    replays.append({"engine":"independent native","case":124,
                    "all_recorded_counters_match":True,"log":local.name,
                    "sha256":sha256(local.read_bytes()).hexdigest()})

result = {
 "status":"PASS",
 "scope":"Read-only full record and source audit; listed fresh selected reruns only, not a new full traversal.",
 "source_sha256":source_hash,
 "all_125_primary_records_verified":True,
 "unresolved_records":0,
 "totals":totals,
 "finite_alternative":{"theta0":str(theta),"D0":str(D),"R0":str(R),
                       "Rhat0":str(Rhat),"tau0":str(tau),"C0":str(C)},
 "analytic_startup_dependency":False,
 "selected_replays":replays,
 "compiler_note":"Fresh selected replay compiler metadata is recorded in selected_replay.json.",
}
dest = HERE.parent/"verification/inherited_forest_replay.json"
dest.write_text(json.dumps(result,indent=2)+"\n")
print(json.dumps(result,indent=2))

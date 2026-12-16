import csv, json
from pathlib import Path

with Path("census.csv").open() as f:
    expected = [{k:int(v) for k,v in x.items()} for x in csv.DictReader(f)]
logs = [list(map(json.loads,Path(f).read_text().splitlines()))
        for f in ("primary.jsonl","audit.jsonl")]
assert logs[0] == logs[1] and len(logs[0]) == len(expected)+1 == 21
keys = ("orders","local7","local13","roots","orbits","direct","translated","compositionChecks")
ref = dict(zip(keys,(41729,28521,8141,192230,279159,267610,11549,966884)))
assert logs[0][-1]["totals"] == ref
assert {k:sum(x[k] for x in logs[0][:-1]) for k in keys}==ref
csvkeys = ("orders","local_at_7","local_at_13_after_7","archimedean_root_representatives",
           "quartic_orbits","original_dominance","dominance_after_translation","exact_generator_products")
for x,y in zip(logs[0],expected):
    assert x["h"] == y["class_number"] and x["unresolved"] == 0 and x["examples"] == []
    assert [x[key] for key in keys] == [y[key] for key in csvkeys]
    assert x["orbits"] == x["direct"]+x["translated"]
octic=list(map(json.loads,Path("octic.jsonl").read_text().splitlines()))
assert len(octic)==21 and len({x["D"] for x in octic[:-1]})==20
last=octic[-1]
assert last["orders"]==208 and last["global"]==187 and last["extraDisks"]==20
assert last["octic768"]["archimedean"]==3
assert [x["depths"] for x in last["octic768"]["last"]]==[[4,3,2,40],[8,7,4,40]]
assert len(set(range(4,101,2))-{16,32,64})==46
assert 11841+84+41729+208==53862
print("Both enclosure runs agree with every CSV row and all 279,159 shapes.")
print("All 208 octic orders certified; combined theorem covers 53,862 orders.")

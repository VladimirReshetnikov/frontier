#!/usr/bin/env python3
"""Check input identities and a rigorous decimal enclosure of the endpoint."""
from pathlib import Path
from fractions import Fraction
from hashlib import sha256
import json

ROOT = Path(__file__).resolve().parents[1]
manifest = json.loads((ROOT / "verification/input_manifest.json").read_text())
receipts = []
for item in manifest:
    path = ROOT / item["archive_path"]
    data = path.read_bytes()
    digest = sha256(data).hexdigest()
    assert len(data) == item["bytes"]
    assert digest == item["sha256"]
    receipts.append({"name": item["original_name"], "sha256": digest, "passed": True})

cube = Fraction(182250, 409)
lower = Fraction(7638030876468966, 10**15)
upper = Fraction(7638030876468967, 10**15)
assert lower**3 < cube < upper**3
old_cube = Fraction(12150000, 27251)
assert cube < old_cube
assert Fraction(9, 2) < lower
assert Fraction(7638031, 1000000)**3 > cube
theta0 = Fraction(327, 200)
for boundary, weight, cap in [
    (Fraction(5574, 10000), Fraction(1, 2), Fraction(557285, 10**6)),
    (Fraction(5962, 10000), Fraction(321, 500), Fraction(509546, 10**6)),
]:
    assert (theta0/(1+weight*boundary)-1)/(1-weight) <= cap
result = {
    "status": "PASS",
    "input_archives": receipts,
    "endpoint_cube": str(cube),
    "strict_decimal_interval": ["7.638030876468966", "7.638030876468967"],
    "short_rigorous_upper_bound": "7.638031",
    "strict_improvement_over_strongest_attachment": True,
    "cap_cover_rational_roundings": "PASS",
}
print(json.dumps(result, indent=2))


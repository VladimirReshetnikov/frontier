#!/usr/bin/env python3
"""Replay the frozen convex duals using only rational arithmetic."""
from fractions import Fraction as F
from pathlib import Path
import json
from full_product_diagonal import exact_certificate, serial

ROOT = Path(__file__).resolve().parent.parent


def val(x):
    return F(x["rational"])


def main():
    data = json.loads((ROOT/"verification/diagonal_candidate.json").read_text())
    theta = val(data["theta"])
    assert theta == F(81859, 50000)
    uniform, special = data["uniform"], data["special"]
    e = val(uniform["e"])
    M = val(uniform["M"])
    L = 3+e
    assert M*M > 3*theta and M < 3 and 2*M > L
    assert val(uniform["d"]) == F(31170461, 500000000)
    assert val(special["d"]) == F(59689623, 10**9)
    Ms = (2+e)/2+theta/(1+(2+e)/2)
    m0 = F(5, 3)-theta
    me = (5+e)/3-theta
    assert 0 < m0 < me
    assert 3-Ms-2*m0 > 0
    assert 2*Ms-L+me > 0
    assert [val(x) for x in uniform["weights"]] == [M, L-M, F(0)]
    assert [val(x) for x in special["weights"]] == [Ms, L-Ms-me, me]
    results = {}
    for name in ["uniform", "special"]:
        rec = data[name]
        certificate = exact_certificate(
            val(rec["beta"]), val(rec["e"]), val(rec["M"]),
            val(rec["d"]), [val(x) for x in rec["p0"]],
            ell=val(rec["ell"]), u=val(rec["u"]),
            weights=[val(x) for x in rec["weights"]])
        assert all(certificate["checks"].values())
        for key in ["mu", "nu", "T", "C", "margin", "correction"]:
            assert certificate[key] == val(rec[key]), key
        assert certificate["margin"] > F(713 if name == "uniform" else 711, 10**10)
        results[name] = serial(certificate)
        print(name, "PASS", "rational margin >", "71/1000000000")
    (ROOT/"verification/diagonal_primary_checked.json").write_text(
        json.dumps({"status": "PASS", "certificates": results}, indent=2)+"\n")


if __name__ == "__main__":
    main()

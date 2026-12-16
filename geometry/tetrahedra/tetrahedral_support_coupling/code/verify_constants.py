#!/usr/bin/env python3
"""Exact constants and outward rounding for the stated main parameter set.

Every assertion that supports the proof uses Fraction or integer arithmetic.
Decimal arithmetic is used only to format displayed upper bounds.
The finite contact alternative is verified separately by verify_contacts.cpp.
"""
from fractions import Fraction as F
from decimal import Decimal, getcontext
from itertools import combinations
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parent.parent
getcontext().prec = 60


def ceil(q):
    return -(-q.numerator // q.denominator)


def packed(q):
    q = F(q)
    return {"exact": str(q), "decimal": str(Decimal(q.numerator) / Decimal(q.denominator))}


def gap(e):
    d = e - F(3, 20) * e * e
    h = e - d
    A = 1 - d * (3 + h) ** 2 / 3 + d * d * (3 + h) - d ** 3
    B = 1 - d * (3 + e) ** 2 / 3 + d * d * (3 + e) - d ** 3
    b = 2 * d + F(2, 3) * d * (e - 2 * d)
    c = (F(7, 10) - d) ** 2
    assert 0 < e <= F(7, 100) and 0 < d < e
    assert A - b * d == B
    assert B > F(7, 10) and 3 * c * B - b * (A + 3 * c * d) > 0
    return d, 2 * A


def endpoint(theta):
    return (Decimal(729 * theta.denominator) / Decimal(theta.numerator)) ** (Decimal(1) / 3)


def determinant(rows):
    a, b, c = rows
    return (a[0] * (b[1] * c[2] - b[2] * c[1])
            - a[1] * (b[0] * c[2] - b[2] * c[0])
            + a[2] * (b[0] * c[1] - b[1] * c[0]))


def main():
    theta = F(163, 100)
    e = F(545, 8192)
    D = 2 + e
    R = F(35307, 10000)
    Q = 2 ** 20
    S = 6 * Q
    H = 10 ** 6
    d, authorized = gap(e)
    assert D == F(16929, 8192)
    assert d == F(17680345, 268435456)
    assert authorized > theta and R ** 3 > 27 * theta
    assert (R - F(1, 10000)) ** 3 < 27 * theta
    Rhat = F(ceil(R * Q), Q)
    C = F(ceil((R - 1 - D) * H), H)
    assert Rhat == F(57847, 16384)
    assert C == F(464172, 10 ** 6)
    assert Rhat >= R and C >= R - 1 - D
    tau = Rhat ** 3 / 27
    assert tau > theta

    # The common rational hypotheses of the variance argument.
    M = F(67, 30)
    V0 = F(1159, 450)
    assert M * M + (3 - M) ** 2 - 3 == V0
    assert 3 * F(83, 50) < M * M
    assert F(73, 100) * (F(307, 100) - F(73, 100)) ** 2 / 4 == F(999297, 10 ** 6)
    cauchy_margin = (1 - F(2149, 200000)) ** 2 - V0 * F(207, 82) * F(3, 20)
    assert cauchy_margin == F(5525746241, 1640000000000) > 0

    # The complementary-excursion cover is an exact rational cover.
    caps = []
    for lo, hi in [(591750, 630000), (553500, 591750)]:
        candidates = []
        for n in range(1, 1000):
            t = F(n, 1000)
            c = (theta / (1 + t * F(lo, H)) - 1) / (1 - t)
            candidates.append((ceil(c * H), c, t))
        cnum, exact, t = min(candidates)
        assert (1 + t * F(lo, H)) * (1 + (1 - t) * F(cnum, H)) >= theta
        caps.append({"bin_lower": lo, "bin_upper": hi, "other_cap": cnum,
                     "weight": str(t), "unrounded_cap": str(exact)})
    assert caps[0]["other_cap"] == 506263 and caps[1]["other_cap"] == 553359
    rectangles = [[630000, 506263], [506263, 630000],
                  [591750, 553359], [553359, 591750], [553500, 553500]]
    assert F(630000, H) == theta - 1

    # Enumerate all possible row-vertex determinant denominators.
    normals = []
    for j in range(3):
        for sign in [-1, 1]:
            n = [0, 0, 0]
            n[j] = sign
            normals.append(n)
    for j in range(3):
        for k in range(3):
            if j != k:
                n = [0, 0, 0]
                n[j], n[k] = 1, -1
                normals.append(n)
    determinants = sorted({determinant([[1, 1, 1], a, b]) for a, b in combinations(normals, 2)})
    assert all(d == 0 or 6 % abs(d) == 0 for d in determinants)
    assert set(determinants) == {-3, -2, -1, 0, 1, 2, 3}

    # Conservative signed-128 envelope; see ARITHMETIC_AUDIT_MAIN.md.
    integer_envelope = 105000 * H * Q * S ** 3
    assert integer_envelope < 2 ** 125 < 2 ** 127
    assert 27 * 2 * F(31, 10) ** 3 + 4 ** 3 < 1700
    assert 4 * 3 * F(21, 10) * 1700 == 42840
    assert 3 * 1700 + 16 * 27 * F(31, 10) < 6440
    assert 42840 + 16 * 27 * 47 + 6440 * F(63, 10) < 105000

    # The final reflected-budget transfer from the newly verified domain.
    target = F(326001, 200000)
    target_e = F(33273, 500000)
    target_d, target_authorized = gap(target_e)
    Gamma = 2 + target_e
    kappa = D / Gamma
    h = (1 - kappa) / 3
    target_R = F(176531, 50000)
    G = target + 2 * (target - 1) / (target + 1)
    budget = kappa * target_R + (1 - kappa) * G
    defect = kappa ** 2 * (target_R - 1) + D * (1 - 2 * kappa)
    margins = {
        "depth_authorization": target_authorized - target,
        "pair_transfer": theta - (1 + kappa * (target - 1)),
        "row_cap_transfer": 2 * h - (target - theta),
        "corner_cube_transfer": 27 * theta - budget ** 3,
        "defect_transfer": R - 1 - D - defect,
        "volume_ceiling": target_R ** 3 - 27 * target,
        "G_less_R": target_R - G,
    }
    assert D < Gamma and all(m > 0 for m in margins.values())
    old_upper = endpoint(F(81, 50))
    new_upper = endpoint(target)
    decrease = old_upper - new_upper
    width_fraction = decrease / (old_upper - Decimal(9) / 2)
    output = {
        "status": "all exact constant and rounding checks passed",
        "finite_parameters": {k: packed(v) for k, v in {
            "theta": theta, "e": e, "d": d, "D": D, "R": R, "Rhat": Rhat,
            "tau": tau, "C": C, "authorized_threshold": authorized}.items()},
        "endpoint_scale": Q, "row_vertex_scale": S,
        "cover_denominator": H, "rectangles": rectangles, "cap_derivations": caps,
        "row_vertex_determinants": determinants,
        "signed128_absolute_envelope": integer_envelope,
        "cauchy_margin": packed(cauchy_margin),
        "transfer_parameters": {k: packed(v) for k, v in {
            "theta": target, "e": target_e, "d": target_d, "Gamma": Gamma,
            "kappa": kappa, "h": h, "R": target_R, "G": G,
            "uniform_budget": budget, "defect_budget": defect}.items()},
        "transfer_margins": {k: packed(v) for k, v in margins.items()},
        "display": {"old_upper": str(old_upper), "new_upper": str(new_upper),
                    "decrease": str(decrease), "old_interval_width": str(old_upper - Decimal(9) / 2),
                    "new_interval_width": str(new_upper - Decimal(9) / 2),
                    "interval_width_decrease_percent": str(100 * width_fraction)},
    }
    dest = ROOT / "verification" / "constants_checked.json"
    dest.parent.mkdir(exist_ok=True)
    dest.write_text(json.dumps(output, indent=2) + "\n")
    print("PASS: exact constants, cover, rounding, arithmetic envelope and final transfer")
    print("Upper endpoint:", new_upper)
    print("Saved:", dest)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Exact parameter and integer-range audit of the finite verifier.

This checks arithmetic for GN=DN. It does not assert a support-depth lemma,
execute the finite forest, or prove coverage from selected cases. Every proof
comparison uses Python integers or Fraction; decimals are display only.
The only permitted source change is a nonnegative multiplier-array extension.
"""
from argparse import ArgumentParser
from decimal import Decimal, getcontext
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import hashlib
import json
import re

SOURCE_SHA = "2bba2e7cb83400ba669f7ee3ed1ca949794e2d75d2911e2c311c6589c38baa9b"
LATE_PREFIX = """ // Additional nonnegative defect weights, tried after the original candidates.
 // These enrich certificate search without changing an acceptance condition.
 if(edges.size()){
  const std::size_t original_count=cs.size();
  for(std::size_t c=0;c<original_count;c++)if(cs[c].mu==0){
   for(I mu:{"""
LATE_SUFFIX = """}){Cand v=cs[c];v.mu=mu;cs.push_back(v);}
  }
 }
"""


def require(condition, message):
    if not condition:
        raise ValueError(message)


def ceil(q):
    q = F(q)
    return -(-q.numerator // q.denominator)


def pack(q):
    q = F(q)
    return {"exact": str(q), "decimal": str(Decimal(q.numerator) / Decimal(q.denominator))}


def audit(tn, td, dn, dd, source, max_mu=None):
    getcontext().prec = 60
    gn = dn
    Q, CD, FD, RD = 2**20, 10**6, 10**6, 10000
    S = 6 * Q
    source_bytes = source.read_bytes()
    source_text = source_bytes.decode("utf-8")
    normalize_text = source_text
    late_array = []
    late_match = re.search(re.escape(LATE_PREFIX) + r"([0-9, ]+)" + re.escape(LATE_SUFFIX),
                           normalize_text)
    if late_match is not None:
        late_array = [int(x.strip()) for x in late_match.group(1).split(",")]
        require(normalize_text[:late_match.start()].endswith(
            " if(edges.size()){Cand v;v.k.fill(0);v.mu=1;cs.push_back(v);}\n"),
            "Late multiplier extension appears at an unaudited program location")
        normalize_text = normalize_text[:late_match.start()] + normalize_text[late_match.end():]
    mus_match = re.search(r"constexpr I mus\[\]=\{([0-9, ]+)\};", normalize_text)
    require(mus_match is not None, "Cannot identify primary multiplier array")
    multiplier_array = [int(x.strip()) for x in mus_match.group(1).split(",")]
    actual_max_mu = max([12, 1] + multiplier_array + late_array)
    if max_mu is None:
        max_mu = actual_max_mu
    require(actual_max_mu <= max_mu and max_mu >= 0, "Declared multiplier bound is too small")
    normalized = (normalize_text[:mus_match.start()] +
                  "constexpr I mus[]={0,2,4,6,7,8,12,16};" +
                  normalize_text[mus_match.end():]).encode("utf-8")
    normalized_sha = hashlib.sha256(normalized).hexdigest()
    require(normalized_sha == SOURCE_SHA,
            "Only the audited nonnegative multiplier extensions are covered by this audit")
    require(td > 0 and 0 < dd <= Q and Q % dd == 0, "Positive denominators; DD must divide 2^20")
    theta, D = F(tn, td), F(dn, dd)
    require(1 < theta < F(33, 20), "Audit requires 1 < theta < 1.65")
    require(2 <= D < F(21, 10), "Audit requires 2 <= D < 2.1")
    DQ = dn * (Q // dd)
    rn = 30000
    while td * rn**3 < 27 * tn * RD**3:
        rn += 1
    R = F(rn, RD)
    Rhat = F(ceil(Q * R), Q)
    C = F(ceil(FD * (R - 1 - D)), FD)
    cn = C.numerator * (FD // C.denominator)
    tau = Rhat**3 / 27
    require((R - F(1, RD))**3 < 27 * theta <= R**3, "Volume ceiling is not minimal")
    require(theta <= tau and R < 4 and Rhat < 4 and 0 < C < 1, "Coarse arithmetic invariants")
    require(R > 1 + D, "Budget endpoint requires R-1 > D")
    require(C >= R - 1 - D, "Defect threshold was not rounded outward")

    # Reconstruct cover() independently through exact rational inequalities.
    largest = ceil((theta - 1) * CD)
    root = 0
    while (1 + F(root, 20000))**2 < theta:
        root += 1
    central = 100 * root
    require(0 <= central <= largest < 650000, "Cap range required by auxiliary audit")
    require((1 + F(central, 2 * CD))**2 >= theta, "Central square does not cover diagonal")
    rects = [None] * 5
    derivations = []
    for j in range(2):
        lo = central + (largest - central) * j // 2
        hi = central + ceil(F((largest - central) * (j + 1), 2))
        candidates = [(largest, F(largest, CD), None)]
        for n in range(1, 1000):
            t = F(n, 1000)
            exact = (theta / (1 + t * F(lo, CD)) - 1) / (1 - t)
            candidates.append((ceil(CD * exact), exact, t))
        cap, exact, weight = min(candidates, key=lambda x: x[0])
        require(cap >= 0, "Negative cap not covered by audit")
        if weight is not None:
            require((1 + weight * F(lo, CD)) * (1 + (1 - weight) * F(cap, CD)) >= theta,
                    "Secondary cap was not rounded outward")
        idx = 2 * (1 - j)
        rects[idx], rects[idx + 1] = [hi, cap], [cap, hi]
        derivations.append({"lower": lo, "upper": hi, "cap": cap,
                            "weight": str(weight) if weight is not None else "endpoint",
                            "unrounded": str(exact)})
    rects[4] = [central, central]

    # Complete enumeration of the possible row-normal determinants.
    normals = []
    for j in range(3):
        for sign in (-1, 1):
            n = [0, 0, 0]; n[j] = sign; normals.append(n)
    for j in range(3):
        for k in range(3):
            if j != k:
                n = [0, 0, 0]; n[j] = 1; n[k] = -1; normals.append(n)
    def det(a, b, c):
        return (a[0] * (b[1]*c[2] - b[2]*c[1])
                - a[1] * (b[0]*c[2] - b[2]*c[0])
                + a[2] * (b[0]*c[1] - b[1]*c[0]))
    ds = sorted({det([1, 1, 1], a, b) for a, b in combinations(normals, 2)})
    require(ds == [-3, -2, -1, 0, 1, 2, 3], "Unexpected row vertex denominator")

    # Coarse envelopes retain the original audit's explicit termwise bounds.
    # Bound every main-stage term before cancellation. At most four rows,
    # depth D<2.1, row sum<3.1, corner difference<1700 S^3, k_i<=3.
    corner_terms = 42840
    defect_term = 47 * 27 * max_mu
    coefficient = 5100 + ceil(27 * F(31, 10) * max_mu)
    correction = ceil(F(63, 10) * coefficient)
    principal_coefficient = corner_terms + defect_term + correction
    principal = principal_coefficient * FD * Q * S**3
    pure_row = 67 * FD * Q * S**2
    pure_interval = ceil(4 * F(21, 10)**2 * Q**2 * FD)
    geometry64 = 336 * Q
    require(principal < 2**127, "Main signed-128 envelope exceeded")
    require(pure_row < 2**92 and pure_interval < 2**65, "Defect stage envelope exceeded")
    require(geometry64 < 2**29 < 2**63, "Row geometry envelope exceeded")
    require(D < F(21, 10) and 1 + D < F(31, 10), "Depth and row invariants")

    gnum = tn*tn + 3*tn*td - 2*td*td
    gden = td*(tn+td)
    require(gnum > 0 and gden > 0, "Uniform budget constants must be positive")
    Bcap = 3 * largest
    endpoints = []
    for u, v in [(dn, gn), (dn*RD, dd*(rn-RD))]:
        require(v >= u > 0, "Invalid support endpoint argument")
        num = (3*u*u*rn*Q*CD + u*(v-u)*(2*CD+Bcap)*RD*Q
               + 2*DQ*(v-u)*v*RD*CD)
        den = 3*u*v*RD*CD
        require(num + den < 2**115, "Auxiliary endpoint or directed division exceeds envelope")
        endpoints.append({"u": u, "v": v, "numerator_bound": num,
                          "denominator": den, "numerator_bits": num.bit_length()})
    computed_cn = ceil(F((dn*dn*(rn-RD)*dd + dn*(gn-2*dn)*gn*RD)*FD,
                         gn*gn*RD*dd))
    require(computed_cn == cn, "CN formula disagrees with exact specialization GN=DN")

    # Products evaluated before signed-128 promotion in the C++ source.
    small64 = {
        "parameters": max(abs(tn), abs(td), abs(dn), abs(dd), abs(gn)),
        "GN_times_CD": gn*CD, "TD_times_QplusDQ": td*(Q+DQ),
        "depth_cap_inner": 3*gn*(Q+DQ)+6*abs(gn-dn)*Q,
        "three_GN": 3*gn,
        "DN_times_RD": dn*RD, "DD_times_RNminusRD": dd*(rn-RD),
        "gnum_termwise": tn*tn + 3*tn*td + 2*td*td,
        "gden": gden, "startup_bounds": 3*dd,
        "cover_central": central, "cover_roots": (20000+root),
        "cover_weight_times_cap": 999*largest,
        "six_budget_units": 24*Q,
        "depth_temporaries": 30*DQ,
        "multiplier_times_27": 27*max_mu,
    }
    require(max(small64.values()) < 2**63, "Unpromoted signed-64 expression exceeds range")
    uniform_num = (dn*rn*gden + abs(gn-dn)*gnum*RD)*Q
    uniform_den = gn*RD*gden
    defect_num = (dn*dn*(rn-RD)*dd + abs(dn*(gn-2*dn)*gn*RD))*FD
    defect_den = gn*gn*RD*dd
    cover_num = 1000*(tn*1000*CD + td*(1000*CD+999*largest))*CD
    cover_den = td*999*(1000*CD+999*largest)
    bounds128 = {
        "uniform_numerator_abs": uniform_num, "uniform_denominator": uniform_den,
        "defect_numerator_abs": defect_num, "defect_denominator": defect_den,
        "depth_cap_left": td*(Q+DQ)*(3*gn*(Q+DQ)+6*abs(gn-dn)*Q),
        "depth_cap_right": 9*tn*gn*Q*Q,
        "cover_numerator_abs": cover_num, "cover_denominator": cover_den,
        "volume_cube_left": td*rn**3, "volume_cube_right": 27*tn*RD**3,
        "cover_root_left": td*(20000+root)**2,
        "cover_root_right": tn*400000000,
    }
    require(max(bounds128.values()) < 2**90, "Auxiliary signed-128 envelope exceeded")
    require(max(uniform_num+uniform_den, defect_num+defect_den, cover_num+cover_den) < 2**90,
            "Directed-division correction exceeds range")

    # Every exact quotient narrowed to I is small at these fixed parameters.
    require(ceil(F(endpoints[1]["numerator_bound"], endpoints[1]["denominator"])) < 10*Q,
            "Endpoint quotient not within signed-64 narrowing envelope")
    require(ceil(F(uniform_num, uniform_den)) < 4*Q, "Uniform quotient too large")
    require(abs(computed_cn) < FD, "CN narrowing envelope")
    source_sha = hashlib.sha256(source_bytes).hexdigest()
    return {
        "status": "PASS", "scope": "Exact parameter and native arithmetic audit only; no geometric depth authorization or exhaustive traversal claimed.",
        "source_sha256": source_sha, "normalized_source_sha256": normalized_sha,
        "source_change_scope": "Only the primary nonnegative multiplier array and/or the audited late-order extension may differ from the inherited source.",
        "multiplier_array": multiplier_array, "late_multiplier_array": late_array, "max_mu": max_mu,
        "parameters": [tn, td, dn, dd, gn],
        "values": {k: pack(v) for k, v in dict(theta=theta, D=D, R=R, Rhat=Rhat,
                      tau=tau, C=C, raw_defect=R-1-D).items()},
        "Q": Q, "S": S, "DQ": DQ, "RN": rn, "CN": cn, "gnum": gnum, "gden": gden,
        "rectangles": rects, "cap_derivations": derivations,
        "row_vertex_determinants": ds, "principal_envelope": principal,
        "principal_term_bounds": {"corner": corner_terms, "defect": defect_term,
                                  "coefficient": coefficient, "correction": correction,
                                  "total": principal_coefficient},
        "pure_defect_rows_envelope": pure_row, "pure_defect_interval_envelope": pure_interval,
        "row_geometry_envelope": geometry64, "auxiliary_endpoints": endpoints,
        "unpromoted_signed64_bounds": small64, "other_integer_bounds": bounds128,
    }


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("theta_num", type=int)
    parser.add_argument("theta_den", type=int)
    parser.add_argument("depth_num", type=int)
    parser.add_argument("depth_den", type=int)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--max-mu", type=int, help="Optional explicit upper bound; otherwise inferred from source")
    args = parser.parse_args()
    result = audit(args.theta_num, args.theta_den, args.depth_num, args.depth_den, args.source, args.max_mu)
    encoded = json.dumps(result, indent=2) + "\n"
    if args.output:
        args.output.write_text(encoded)
    print(encoded, end="")


if __name__ == "__main__":
    main()

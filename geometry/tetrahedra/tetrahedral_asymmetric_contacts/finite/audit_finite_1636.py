#!/usr/bin/env python3
"""Exact finite-domain and integer-range audit at theta0=409/250.

This file checks only the algebraic contact theorem and its C++ arithmetic.
It intentionally makes no analytic support-depth authorization claim.
Every acceptance comparison uses Python integers or Fraction.
"""
from fractions import Fraction as F
from decimal import Decimal, localcontext
from itertools import combinations
from pathlib import Path
import hashlib
import json

ROOT = Path(__file__).resolve().parent.parent
SOURCE_HASH = "2bba2e7cb83400ba669f7ee3ed1ca949794e2d75d2911e2c311c6589c38baa9b"


def ceil(q):
    return -(-q.numerator // q.denominator)


def pack(q):
    q = F(q)
    with localcontext() as ctx:
        ctx.prec = 70
        return {"exact": str(q), "decimal": str(Decimal(q.numerator) / Decimal(q.denominator))}


def main():
    TN, TD, DN, DD, GN = 409, 250, 16922, 8192, 16922
    Q, H, RD = 2**20, 10**6, 10000
    S, DQ = 6*Q, DN*(Q//DD)
    theta, D = F(TN, TD), F(DN, DD)
    assert Q % DD == 0 and GN == DN
    assert 2 < D < F(21, 10)
    assert 1 < theta < 2
    # The contracted depth domain has D-a_i>0 for each i.
    assert (1 + D)**2 > 3*theta

    RN = 30000
    while TD*RN**3 < 27*TN*RD**3:
        RN += 1
    R = F(RN, RD)
    assert RN == 35350
    assert (R-F(1, RD))**3 < 27*theta < R**3
    Rhat = F(ceil(R*Q), Q)
    tau = Rhat**3/27
    CN = ceil(F((DN*DN*(RN-RD)*DD+DN*(GN-2*DN)*GN*RD)*H,
                GN*GN*RD*DD))
    C = F(CN, H)
    assert CN == 469327
    assert tau > theta and C > R-1-D

    # Independently reconstruct the outward five-rectangle cover.
    dd = ceil((theta-1)*H)
    central = 0
    while TD*(20000+central)**2 < TN*400000000:
        central += 1
    s0 = central*100
    assert dd == 636000 and s0 == 558200
    assert (1+F(s0, 2*H))**2 >= theta
    assert (1+F(s0-100, 2*H))**2 < theta
    caps = []
    rectangles = [[0, 0] for _ in range(5)]
    for j in range(2):
        lo = s0 + (dd-s0)*j//2
        hi = s0 + ceil(F((dd-s0)*(j+1), 2))
        candidates = []
        for n in range(1, 1000):
            t = F(n, 1000)
            q = (theta/(1+t*F(lo, H))-1)/(1-t)
            candidates.append((ceil(q*H), q, t))
        cn, raw, t = min(candidates)
        assert raw <= F(cn, H) < raw+F(1, H)
        assert (1+t*F(lo, H))*(1+(1-t)*F(cn, H)) >= theta
        rectangles[2*(1-j)] = [hi, cn]
        rectangles[2*(1-j)+1] = [cn, hi]
        caps.append({"lo": lo, "hi": hi, "cap": cn,
                     "weight": str(t), "unrounded_cap": str(raw)})
    rectangles[4] = [s0, s0]
    expected = [[636000, 510186], [510186, 636000],
                [597100, 558049], [558049, 597100], [558200, 558200]]
    assert rectangles == expected
    assert caps[0]["lo"] == s0
    assert caps[0]["hi"] == caps[1]["lo"]
    assert caps[1]["hi"] == dd

    # All possible row boundary normal determinants divide six.
    normals = []
    for j in range(3):
        for sign in [-1, 1]:
            n = [0, 0, 0]; n[j] = sign; normals.append(n)
    for j in range(3):
        for k in range(3):
            if j != k:
                n = [0, 0, 0]; n[j] = 1; n[k] = -1; normals.append(n)
    def det(a, b, c):
        return (a[0]*(b[1]*c[2]-b[2]*c[1])
                - a[1]*(b[0]*c[2]-b[2]*c[0])
                + a[2]*(b[0]*c[1]-b[1]*c[0]))
    determinants = sorted({det([1,1,1], a, b) for a, b in combinations(normals, 2)})
    assert determinants == [-3, -2, -1, 0, 1, 2, 3]

    # The original principal-expression envelope uses only these invariants.
    assert 1+D < F(31, 10) and 0<C<1 and Rhat<4
    principal = 105000*H*Q*S**3
    pure_rows = 67*H*Q*S*S
    assert principal < 2**125 < 2**127
    assert pure_rows < 2**92
    assert 336*Q < 2**29 < 2**63

    # budget() evaluates both endpoints even though GN=DN forces its return
    # value to equal ceil(R*Q).  Audit the evaluated expressions as well.
    Bcap = 3*dd
    endpoints = []
    for u, v in [(DN, GN), (DN*RD, DD*(RN-RD))]:
        assert v >= u > 0
        numerator = (3*u*u*RN*Q*H + u*(v-u)*(2*H+Bcap)*RD*Q
                     + 2*DQ*(v-u)*v*RD*H)
        denominator = 3*u*v*RD*H
        assert numerator+denominator < 2**115
        assert ceil(F(numerator, denominator)) < 2**63
        endpoints.append({"u":u, "v":v, "maximum_numerator":numerator,
                          "denominator":denominator,
                          "directed_division_envelope":numerator+denominator})
    gnum = TN*TN + 3*TN*TD - 2*TD*TD
    gden = TD*(TN+TD)
    assert max(GN*H, TD*(Q+DQ), DN*RD, DD*(RN-RD), gnum, gden,
               3*GN*(Q+DQ), 6*abs(GN-DN)*Q, 432000000) < 2**63
    aux = {
      "uniform_budget_numerator_abs":(DN*RN*gden+abs(GN-DN)*gnum*RD)*Q,
      "uniform_budget_denominator":GN*RD*gden,
      "defect_budget_numerator_abs":(DN*DN*(RN-RD)*DD+abs(DN*(GN-2*DN)*GN*RD))*H,
      "defect_budget_denominator":GN*GN*RD*DD,
      "depth_cap_left":TD*(Q+DQ)*(3*GN*(Q+DQ)+6*abs(GN-DN)*Q),
      "depth_cap_right":9*TN*GN*Q*Q,
      "cover_numerator_abs":1000*(TN*1000*H+TD*(1000*H+999*dd))*H,
      "cover_denominator":TD*999*(1000*H+999*dd),
      "volume_cube_left":TD*RN**3,
      "volume_cube_right":27*TN*RD**3,
    }
    assert max(aux.values()) < 2**90
    for a,b in [("uniform_budget_numerator_abs","uniform_budget_denominator"),
                ("defect_budget_numerator_abs","defect_budget_denominator"),
                ("cover_numerator_abs","cover_denominator")]:
        assert aux[a]+aux[b] < 2**90
    # Directed-division results converted back to signed 64 bits are small.
    assert ceil(theta*Q) < 2**63
    assert ceil((theta-1)*H*1000) < 2**63
    assert ceil(R*Q) < 2**63 and CN < 2**63
    source_sha = hashlib.sha256((ROOT/"finite/verify_contacts.cpp").read_bytes()).hexdigest()
    assert source_sha == SOURCE_HASH
    result = {
      "status":"PASS",
      "scope":"New finite-domain constants and native arithmetic only; no analytic depth startup premise.",
      "source_sha256":source_sha,
      "parameters":[TN,TD,DN,DD,GN],
      "values":{k:pack(v) for k,v in {"theta0":theta,"D0":D,"R0":R,
                   "Rhat0":Rhat,"tau0":tau,"C0":C,"raw_defect":R-1-D}.items()},
      "Q":Q,"S":S,"DQ":DQ,"RN":RN,"CN":CN,"gnum":gnum,"gden":gden,
      "rectangles":rectangles,"cap_derivations":caps,
      "row_vertex_determinants":determinants,
      "principal_envelope":principal,"pure_defect_rows_envelope":pure_rows,
      "auxiliary_endpoints":endpoints,"other_integer_bounds":aux,
    }
    out = ROOT/"verification/theta1636_constants.json"
    out.write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result,indent=2))


if __name__ == "__main__":
    main()

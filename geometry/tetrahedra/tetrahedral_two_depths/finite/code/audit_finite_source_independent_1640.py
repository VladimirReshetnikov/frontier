#!/usr/bin/env python3
"""Parameter-specific independent arithmetic companion to FINITE_SOURCE_REVIEW.

This does not import the supplied auditors, and does not repeat the finite
traversal.  The fixed source hash ties the numerical envelopes below to the
source that was read and reviewed.  Domain and algorithm arguments are in the
accompanying Markdown review.
"""
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import hashlib
import json
import sys

DEFAULT = Path(__file__).resolve().parent / 'verify_contacts.cpp'
source = Path(sys.argv[1]) if len(sys.argv) > 1 else DEFAULT
digest = hashlib.sha256(source.read_bytes()).hexdigest()
assert digest == '5c93ff1ff9ad3c61b880094deb7a4962cedebe095cc0f48893b65809935d430c'

TN, TD, DN, DD, GN = 41, 25, 16928, 8192, 16928
Q, S, CD, FD, RD = 2**20, 6*2**20, 10**6, 10**6, 10**4
D, theta = F(DN, DD), F(TN, TD)
DQ = DN*(Q//DD)
assert Q % DD == 0 and GN == DN
assert F(2) <= D < F(21,10) and 1 < theta < F(33,20)

def ceilq(x):
    return -(-x.numerator//x.denominator)

def determinant(a):
    return (a[0][0]*(a[1][1]*a[2][2]-a[1][2]*a[2][1])
      -a[0][1]*(a[1][0]*a[2][2]-a[1][2]*a[2][0])
      +a[0][2]*(a[1][0]*a[2][1]-a[1][1]*a[2][0]))

RN = 30000
while F(RN, RD)**3 < 27*theta:
    RN += 1
R0 = F(RN, RD)
CN = ceilq(FD*(R0-1-D))
Rhat = F(ceilq(Q*R0), Q)
C0 = F(CN, FD)
assert (RN, CN, DQ) == (35379,471494,2166784)
assert Rhat == F(1854879,524288) and C0 == F(235747,500000)
assert 0 < C0 < 1 and Rhat < 4
assert (R0-F(1,RD))**3 < 27*theta < R0**3

# Independently reconstruct the five outward cap rectangles.
dd = ceilq((theta-1)*CD)
s = 0
while F(20000+s,20000)**2 < theta:
    s += 1
s0 = 100*s
bands = []
largest_cap_quotient = 0
for j in range(2):
    lo = s0+(dd-s0)*j//2
    hi = s0+ceilq(F((dd-s0)*(j+1),2))
    candidates = [(dd, None)]
    for w in range(1,1000):
        t = F(w,1000)
        c = (theta/(1+t*F(lo,CD))-1)/(1-t)
        rounded = ceilq(CD*c)
        largest_cap_quotient = max(largest_cap_quotient,abs(rounded))
        candidates.append((rounded,w))
    cap, w = min(candidates)
    bands.append(dict(lo=lo,hi=hi,cap=cap,weight=str(F(w,1000))))
rectangles = [[bands[1]['hi'],bands[1]['cap']],
              [bands[1]['cap'],bands[1]['hi']],
              [bands[0]['hi'],bands[0]['cap']],
              [bands[0]['cap'],bands[0]['hi']], [s0,s0]]
assert rectangles == [[640000,512816],[512816,640000],
                       [600650,561200],[561200,600650],[561300,561300]]
assert bands[0]['lo'] == s0 and bands[0]['hi'] == bands[1]['lo']
assert bands[1]['hi'] == dd and F(dd,CD) >= theta-1

# Every possible normal pair, including all choices of minimum coordinate.
normal_determinants = set()
unit = [(1,0,0),(0,1,0),(0,0,1)]
coordinate_normals = unit+[tuple(-v for v in a) for a in unit]
for m in (None,0,1,2):
    normals = list(coordinate_normals)
    if m is not None:
        for j in range(3):
            if j != m:
                normals.append(tuple(int(c==m)-int(c==j) for c in range(3)))
    for a,b in combinations(normals,2):
        normal_determinants.add(determinant([(1,1,1),a,b]))
assert normal_determinants == {-3,-2,-1,0,1,2,3}
assert all(6 % abs(d) == 0 for d in normal_determinants if d)

# Absolute termwise envelopes. They bound intermediate partial sums as well
# as the completed expressions; no cancellation is used.
M = 64
corner_coefficient = 4*F(21,10)*3*1700
defect_coefficient = 27*M*47
affine_coefficient = ceilq(3*1700+27*M*F(31,10))
correction_coefficient = ceilq(F(63,10)*affine_coefficient)
principal_coefficient = int(corner_coefficient)+defect_coefficient+correction_coefficient
principal = principal_coefficient*FD*Q*S**3
pure_row_defect = 67*FD*Q*S**2
pure_interval_defect = ceilq(4*F(21,10)**2*FD*Q**2)
row_geometry = 336*Q
assert principal_coefficient == 189936
assert principal < 2**126 < 2**127
assert pure_row_defect < 2**92 and pure_interval_defect < 2**65
assert row_geometry < 2**29

# Both endpoint expressions are evaluated despite the constant-budget
# simplification; include the arithmetic of the redundant second endpoint.
Bmax = 3*max(v for pair in rectangles for v in pair)
endpoints = []
for u,v in [(DN,GN),(DN*RD,DD*(RN-RD))]:
    term1 = 3*u*u*RN*Q*CD
    term2 = abs(u*(v-u)*(2*CD+Bmax)*RD*Q)
    term3 = abs(2*DQ*(v-u)*v*RD*CD)
    num_bound = term1+term2+term3
    den = 3*u*v*RD*CD
    assert den > 0 and num_bound+den-1 < 2**127
    quotient_bound = ceilq(F(num_bound,den))
    assert quotient_bound < 2**63
    endpoints.append(dict(u=u,v=v,numerator_bound=num_bound,
                          denominator=den,quotient_bound=quotient_bound))

gnum = TN*TN+3*TN*TD-2*TD*TD
gden = TD*(TN+TD)
uniform_num = (DN*RN*gden+abs(GN-DN)*abs(gnum)*RD)*Q
uniform_den = GN*RD*gden
defect_num = (DN*DN*(RN-RD)*DD+abs(DN*(GN-2*DN)*GN*RD))*FD
defect_den = GN*GN*RD*DD
assert uniform_num+uniform_den-1 < 2**127
assert defect_num+defect_den-1 < 2**127
assert ceilq(F(uniform_num,uniform_den)) < 2**63
assert ceilq(F(defect_num,defect_den)) < 2**63

# Large operations that occur before any explicit __int128 promotion.
native64 = {
    'GN_times_CD': GN*CD,
    'TD_times_Q_plus_DQ': TD*(Q+DQ),
    'depth_cap_inner': 3*GN*(Q+DQ),
    'DN_times_RD': DN*RD,
    'DD_times_RN_minus_RD': DD*(RN-RD),
    'gnum_termwise': TN*TN+3*TN*TD+2*TD*TD,
    'gden': gden,
    'late_multiplier_times_27_times_FD': M*27*FD,
    'corner_multiplier_times_FD': 3*FD,
    'transient_contraction_envelope': 30*DQ,
    'Cramer_and_membership_envelope': row_geometry,
    'cover_largest_returned_quotient': largest_cap_quotient,
    'cover_q_times_b': 999*dd,
    'row_vertex_tuple_count': 28**4,
    'six_budget_units': 6*ceilq(Q*R0),
}
assert all(0 <= x < 2**63 for x in native64.values())
assert TD*(Q+DQ)*3*GN*(Q+DQ) < 2**127
assert 9*TN*GN*Q**2 < 2**127
assert TD*RN**3 < 2**127 and 27*TN*RD**3 < 2**127

record = {
    'status':'PASS',
    'scope':'Independent fixed-parameter arithmetic reconstruction and companion source review. No finite traversal or execution-record audit is claimed.',
    'source_sha256':digest,
    'parameters':[TN,TD,DN,DD,GN],
    'thresholds':{'theta0':str(theta),'D0':str(D),'R0':str(R0),
                  'Rhat0':str(Rhat),'tau0':str(Rhat**3/27),'C0':str(C0)},
    'cap_rectangles':rectangles,'cap_bands':bands,
    'normal_determinants':sorted(normal_determinants),
    'principal_term_coefficients':dict(corner=int(corner_coefficient),
      defect=defect_coefficient,affine=affine_coefficient,
      correction=correction_coefficient,total=principal_coefficient),
    'principal_envelope':principal,
    'pure_row_defect_envelope':pure_row_defect,
    'pure_interval_defect_envelope':pure_interval_defect,
    'redundant_endpoint_evaluation_bounds':endpoints,
    'native_signed64_bounds':native64,
}
out = Path(sys.argv[2]) if len(sys.argv) > 2 else Path(__file__).resolve().parents[2] / 'verification/inherited_finite_arithmetic_independent.json'
out.parent.mkdir(parents=True,exist_ok=True)
out.write_text(json.dumps(record,indent=2)+'\n')
print(json.dumps(record,indent=2))

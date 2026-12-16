#!/usr/bin/env python3
"""Exact scalar and native-integer range audit for theta=327/200.

All proof comparisons are rational or integer; decimals are explanatory.
The support-gap lemma with coefficient 2/11 is a mathematical premise,
proved separately in the report. This checks its parameter specialization.
"""
from fractions import Fraction as F
from decimal import Decimal, getcontext
from itertools import combinations
from pathlib import Path
import hashlib
import json

ROOT = Path(__file__).resolve().parent.parent
getcontext().prec = 60

def ceil(q):
    return -(-q.numerator // q.denominator)

def pack(q):
    q = F(q)
    return {"exact": str(q), "decimal": str(Decimal(q.numerator)/Decimal(q.denominator))}

def main():
    TN, TD, DN, DD, GN = 327, 200, 16922, 8192, 16922
    Q, H, RD = 2**20, 10**6, 10000
    S, DQ = 6*Q, DN*(Q//DD)
    theta, D, e, gamma = F(TN, TD), F(DN, DD), F(DN, DD)-2, F(2,11)
    d=e-gamma*e*e; h=e-d
    A=1-d*(3+h)**2/3+d*d*(3+h)-d**3
    B=1-d*(3+e)**2/3+d*d*(3+e)-d**3
    b=2*d+F(2,3)*d*(e-2*d)
    c=(F(7,10)-d)**2
    assert 1<theta<=F(4107,2500) and 0<e<=F(7,100)
    # Exact hypotheses and bootstrap margins for the inherited 2/11 lemma.
    U=F(111,50); Lmax=F(307,100); E=F(7,100)
    assert U*U/3==F(4107,2500)
    assert F(27,20)*(Lmax-F(27,20))**2/4==F(49923,50000)<1
    assert F(27,10)*F(2,11)*E*E==F(1323,550000)<F(1,400)
    assert 2*U*U-6*U+6==F(3171,1250)
    assert F(11,2)-F(66591,12500)-2*F(307,300)*E==F(2209,75000)>0
    assert 0<d<e and 2*A>theta
    assert A-b*d==B and B>F(7,10)
    assert 3*c*B-b*(A+3*c*d)>0
    RN=30000
    while TD*RN**3<27*TN*RD**3: RN+=1
    assert RN==35343
    R=F(RN,RD)
    assert R**3>27*theta and (R-F(1,RD))**3<27*theta
    Rhat=F(ceil(R*Q),Q)
    C=F(ceil((R-1-D)*H),H)
    assert C==F(468627,H)
    tau=Rhat**3/27
    assert tau>theta and C>R-1-D
    gnum=TN*TN+3*TN*TD-2*TD*TD
    gden=TD*(TN+TD)
    cap_data=[]
    for lo,hi in [(596200,635000),(557400,596200)]:
        candidates=[]
        for n in range(1,1000):
            t=F(n,1000)
            q=(theta/(1+t*F(lo,H))-1)/(1-t)
            candidates.append((ceil(q*H),q,t))
        cn, exact, weight=min(candidates)
        assert (1+weight*F(lo,H))*(1+(1-weight)*F(cn,H))>=theta
        cap_data.append({"lower":lo,"upper":hi,"cap":cn,
                         "weight":str(weight),"unrounded":str(exact)})
    assert [x["cap"] for x in cap_data]==[509546,557285]
    rects=[[635000,509546],[509546,635000],[596200,557285],
           [557285,596200],[557400,557400]]
    assert F(635000,H)==theta-1
    assert (1+F(557400,H)/2)**2>=theta
    assert (1+F(557300,H)/2)**2<theta
    # Row normal matrices: the common scale 6Q represents all vertices.
    normals=[]
    for j in range(3):
        for s in [-1,1]:
            n=[0,0,0];n[j]=s;normals.append(n)
    for j in range(3):
        for k in range(3):
            if j!=k:
                n=[0,0,0];n[j]=1;n[k]=-1;normals.append(n)
    def det(a,b,c):
        return a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])
    ds=sorted({det([1,1,1],a,b) for a,b in combinations(normals,2)})
    assert ds==[-3,-2,-1,0,1,2,3]
    # Same source, unchanged candidate family, all invariant bounds retained.
    assert D<F(21,10) and 1+D<F(31,10) and 0<C<1 and Rhat<4
    principal=105000*H*Q*S**3
    assert principal<2**125<2**127
    pure_defect_rows=67*H*Q*S*S
    assert pure_defect_rows<2**92
    assert 336*Q<2**29<2**63
    Bcap=3*635000
    endpoints=[]
    for u,v in [(DN,GN),(DN*RD,DD*(RN-RD))]:
        assert v>=u>0
        numerator=3*u*u*RN*Q*H+u*(v-u)*(2*H+Bcap)*RD*Q+2*DQ*(v-u)*v*RD*H
        denominator=3*u*v*RD*H
        assert numerator+denominator<2**115
        endpoints.append({"u":u,"v":v,"max_numerator":numerator,
                          "denominator":denominator,"numerator_bits":numerator.bit_length()})
    # Explicitly recompute all initialized integer constants.
    CN=ceil(F((DN*DN*(RN-RD)*DD+DN*(GN-2*DN)*GN*RD)*H,GN*GN*RD*DD))
    assert CN==468627
    # The constructor's non-promoted parameter products fit in int64.
    small=[GN*H,TD*(Q+DQ),DN*RD,DD*(RN-RD),gnum,gden,432000000]
    assert max(abs(v) for v in small)<2**63
    # Auxiliary 128-bit expressions are bounded before cancellation.
    uniform_numerator=(DN*RN*gden+abs(GN-DN)*gnum*RD)*Q
    uniform_denominator=GN*RD*gden
    defect_numerator_abs=(DN*DN*(RN-RD)*DD+abs(DN*(GN-2*DN)*GN*RD))*H
    defect_denominator=GN*GN*RD*DD
    depth_cap_left=TD*(Q+DQ)*(3*GN*(Q+DQ)+6*abs(GN-DN)*Q)
    depth_cap_right=9*TN*GN*Q*Q
    cover_numerator_abs=1000*(TN*1000*H+TD*(1000*H+999*635000))*H
    cover_denominator=TD*999*(1000*H+999*635000)
    small128={
      'uniform_budget_numerator_abs':uniform_numerator,
      'uniform_budget_denominator':uniform_denominator,
      'defect_budget_numerator_abs':defect_numerator_abs,
      'defect_budget_denominator':defect_denominator,
      'depth_cap_left':depth_cap_left,'depth_cap_right':depth_cap_right,
      'cover_numerator_abs':cover_numerator_abs,'cover_denominator':cover_denominator,
      'volume_cube_left':TD*RN**3,'volume_cube_right':27*TN*RD**3}
    assert max(small128.values())<2**90
    assert uniform_numerator+uniform_denominator<2**90
    assert defect_numerator_abs+defect_denominator<2**90
    assert cover_numerator_abs+cover_denominator<2**90
    source=ROOT/'code'/'verify_contacts.cpp'
    source_sha=hashlib.sha256(source.read_bytes()).hexdigest()
    assert source_sha=='2bba2e7cb83400ba669f7ee3ed1ca949794e2d75d2911e2c311c6589c38baa9b'
    report={"status":"PASS: exact constants and conservative native arithmetic bounds",
      "source_sha256":source_sha,"parameters":[TN,TD,DN,DD,GN],
      "values":{k:pack(v) for k,v in dict(theta=theta,D=D,e=e,gamma=gamma,d=d,
          A=A,authorized=2*A,authorization_margin=2*A-theta,R=R,Rhat=Rhat,
          tau=tau,C=C,raw_defect=R-1-D,monotonicity=3*c*B-b*(A+3*c*d)).items()},
      "Q":Q,"S":S,"DQ":DQ,"RN":RN,"CN":CN,"gnum":gnum,"gden":gden,
      "rectangles":rects,"cap_derivations":cap_data,"row_vertex_determinants":ds,
      "principal_envelope":principal,"pure_defect_rows_envelope":pure_defect_rows,
      "auxiliary_endpoints":endpoints,"other_integer_bounds":small128,
      "display_upper":str((Decimal(729)*TD/TN)**(Decimal(1)/3))}
    dest=ROOT/'verification'/'constants.json'
    dest.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))

if __name__=='__main__':main()

#!/usr/bin/env python3
"""Independent exact arithmetic and optional full-record audit at supplied rational parameters.

The constants audit proves no analytic depth authorization and does not assert
that the exhaustive search has completed. Pass --records DIRECTORY only after
all 125 runs complete; incomplete or failed manifests are rejected.
Standard library only. Run with assertions enabled.
"""
from fractions import Fraction as F
from decimal import Decimal, getcontext
from itertools import combinations
from pathlib import Path
import argparse,hashlib,json,re

getcontext().prec=55
SOURCE_SHA='2bba2e7cb83400ba669f7ee3ed1ca949794e2d75d2911e2c311c6589c38baa9b'
PARAMETERS=[819,500,16930,8192,16930]
HERE=Path(__file__).resolve().parent
DEFAULT_SOURCE=HERE/'verify_contacts.cpp'

def ceil(x):
    x=F(x);return -(-x.numerator//x.denominator)

def pack(x):
    x=F(x)
    return {'exact':str(x),'decimal':str(Decimal(x.numerator)/Decimal(x.denominator))}

def det(a,b,c):
    return a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])

def constants(source):
    TN,TD,DN,DD,GN=PARAMETERS
    assert hashlib.sha256(source.read_bytes()).hexdigest()==SOURCE_SHA
    Q=2**20;S=6*Q;CD=FD=10**6;RD=10**4
    assert Q%DD==0 and DN==GN and 2*DD<=DN<3*DD
    DQ=DN*(Q//DD);D=F(DN,DD);theta=F(TN,TD)
    assert 1<theta<2 and D<F(21,10) and 1+D<F(31,10)

    RN=30000
    while F(RN,RD)**3<27*theta:RN+=1
    R=F(RN,RD)
    assert (R-F(1,RD))**3<27*theta<=R**3
    Rhat=F(ceil(Q*R),Q);tau=Rhat**3/27
    CN=ceil(FD*(R-1-D));C=F(CN,FD)
    assert C>=R-1-D and tau>=theta
    assert 0<C<1 and Rhat<4
    # Independent reconstruction of the initializer, including cancellation.
    initialized_CN=ceil(F((DN*DN*(RN-RD)*DD+DN*(GN-2*DN)*GN*RD)*FD,GN*GN*RD*DD))
    assert initialized_CN==CN
    gnum=TN*TN+3*TN*TD-2*TD*TD;gden=TD*(TN+TD)

    # Reconstruct the cover with exact rational supporting inequalities.
    dd=ceil((theta-1)*CD)
    s=0
    while (1+F(s,20000))**2<theta:s+=1
    s0=s*100
    assert (1+F(s0,2*CD))**2>=theta
    assert (1+F(s0-100,2*CD))**2<theta
    rects=[None]*5;derivations=[]
    for j in range(2):
        lo=s0+(dd-s0)*j//2
        hi=s0+ceil(F((dd-s0)*(j+1),2))
        candidates=[]
        for k in range(1,1000):
            t=F(k,1000)
            raw=(theta/(1+t*F(lo,CD))-1)/(1-t)
            candidates.append((ceil(CD*raw),raw,t))
        cn,raw,t=min(candidates)
        cn=min(cn,dd)
        assert F(cn,CD)>=raw
        assert (1+t*F(lo,CD))*(1+(1-t)*F(cn,CD))>=theta
        # lo <= b <= hi implies the complementary excursion is <= cn/CD.
        rects[2*(1-j)]=[hi,cn];rects[2*(1-j)+1]=[cn,hi]
        derivations.append({'lo':lo,'hi':hi,'cap':cn,'t':str(t),'raw':str(raw)})
    rects[4]=[s0,s0]
    ordered=sorted((z['lo'],z['hi']) for z in derivations)
    assert ordered[0][0]==s0 and ordered[-1][1]==dd
    assert all(a<=b for a,b in ordered)
    assert all(ordered[i+1][0]<=ordered[i][1] for i in range(len(ordered)-1))
    assert F(dd,CD)>=theta-1
    # Base-five case decoding and complementary pairing, independently checked.
    pairs=[((0,1),(2,3)),((0,2),(1,3)),((0,3),(1,2))]
    def cap(pattern,i,j):
        if i>j:i,j=j,i
        k=j-1 if i==0 else (2 if (i,j)==(1,2) else (1 if (i,j)==(1,3) else 0))
        return rects[(pattern//(5**k))%5][0 if i==0 else 1]
    seen=set()
    for pattern in range(125):
        digits=tuple((pattern//(5**k))%5 for k in range(3));seen.add(digits)
        for k,(ij,kl) in enumerate(pairs):
            assert (cap(pattern,*ij),cap(pattern,*kl))==tuple(rects[digits[k]])
    assert len(seen)==125

    # Every intersection determinant divides 6, so the Cramer scale S is exact.
    normals=[]
    for j in range(3):
        for sign in (-1,1):
            n=[0,0,0];n[j]=sign;normals.append(n)
    for j in range(3):
        for k in range(3):
            if j!=k:
                n=[0,0,0];n[j]=1;n[k]=-1;normals.append(n)
    determinants=sorted({det([1,1,1],a,b) for a,b in combinations(normals,2)})
    assert determinants==[-3,-2,-1,0,1,2,3]
    assert all(6%abs(d)==0 for d in determinants if d)

    # Absolute term bounds: no estimate relies on cancellation.
    # Nonnegative row coordinates sum to <3.1*S. D<2.1; slack<6.3*Q.
    dmax=F(21,10);rowsummax=F(31,10);slackmax=3*dmax
    corner_residual=F(1700) # >27*2*3.1^3 and >4^3
    assert 27*2*rowsummax**3<corner_residual and 4**3<corner_residual
    initial_corner=4*dmax*3*corner_residual
    cached_defect=2*rowsummax**2+1+4*dmax*rowsummax
    assert initial_corner==42840 and cached_defect<F(47)
    weighted_defect=16*27*F(47)
    coefficient=3*corner_residual+16*27*rowsummax
    assert coefficient<F(6440)
    correction=slackmax*6440
    assert initial_corner+weighted_defect+correction<F(105000)
    principal=105000*FD*Q*S**3
    assert principal<2**125<2**127
    row_defect_bound=cached_defect+slackmax*rowsummax
    assert row_defect_bound<67
    pure_rows=67*FD*Q*S**2
    assert pure_rows<2**92
    direct_defect=4*dmax**2*FD*Q*Q
    assert direct_defect<2**65
    assert CN*Q*Q<2**65

    # Ordinary int64 Cramer and membership bounds, including rejected candidates.
    cramer_bound=6*rowsummax*Q
    candidate_bound=6*cramer_bound
    membership_bound=3*candidate_bound
    assert membership_bound<336*Q<2**29<2**63
    assert 28**4<2**32 and 20_000_001*4<2**63
    # In an in-progress sum-contraction pass: lo bounds 1,3,5,9 times DQ;
    # hi lower bounds -2,-2,-4,-8 times DQ; all sums are below 30 DQ.
    assert 30*DQ<2**63

    # Auxiliary support-budget expressions are evaluated despite GN=DN.
    # Since endpoint(DN,GN)=full, budget=min(full,max(endpoint1,endpoint2))
    # equals the constant Rhat*Q. This uses no analytic depth authorization.
    Bcap=3*dd;endpoints=[]
    for u,v in [(DN,GN),(DN*RD,DD*(RN-RD))]:
        assert v>=u>0
        num=3*u*u*RN*Q*CD+u*(v-u)*(2*CD+Bcap)*RD*Q+2*DQ*(v-u)*v*RD*CD
        den=3*u*v*RD*CD
        assert num+den<2**115
        endpoints.append({'u':u,'v':v,'absolute_numerator_bound':num,'denominator':den,'numerator_bits':num.bit_length()})
    assert ceil(F(endpoints[0]['absolute_numerator_bound'],endpoints[0]['denominator']))==ceil(Q*R)
    nonpromoted=[GN*CD,TD*(Q+DQ),DN*RD,DD*(RN-RD),gnum,gden,432000000,2*CD+Bcap]
    assert max(map(abs,nonpromoted))<2**63
    uniform_num=(DN*RN*gden+abs(GN-DN)*gnum*RD)*Q
    uniform_den=GN*RD*gden
    defect_num_abs=(DN*DN*(RN-RD)*DD+abs(DN*(GN-2*DN)*GN*RD))*FD
    defect_den=GN*GN*RD*DD
    aux={
      'uniform_numerator_abs':uniform_num,'uniform_denominator':uniform_den,
      'defect_initializer_numerator_abs':defect_num_abs,'defect_initializer_denominator':defect_den,
      'depth_cap_left':TD*(Q+DQ)*(3*GN*(Q+DQ)+6*abs(GN-DN)*Q),
      'depth_cap_right':9*TN*GN*Q*Q,
      'cover_numerator_abs':1000*(TN*1000*CD+TD*(1000*CD+999*dd))*CD,
      'cover_denominator':TD*999*(1000*CD+999*dd),
      'cube_left':TD*RN**3,'cube_right':27*TN*RD**3,
      'central_square_left':TD*(20000+s)**2,'central_square_right':TN*400000000}
    assert max(aux.values())<2**90
    assert uniform_num+uniform_den<2**90 and defect_num_abs+defect_den<2**90
    assert aux['cover_numerator_abs']+aux['cover_denominator']<2**90
    assert all(v>0 for v in [uniform_den,defect_den,aux['cover_denominator']])

    header=(f'gapdepth {GN}/{DD} kappa={DN}/{GN} defect={CN}/{FD}\n'
            f'theta {TN}/{TD} D {DN}/{DD} R<={RN}/{RD} Q=2^20 Cover'+
            ''.join(f' ({a},{b})/{CD}' for a,b in rects)+'\n')
    return {'status':'EXACT CONSTANTS AND NATIVE ARITHMETIC PASS',
       'scope':'Purely algebraic finite-domain audit; no completed search or analytic depth authorization is asserted by this section.',
       'source_sha256':SOURCE_SHA,'parameters':PARAMETERS,
       'values':{k:pack(v) for k,v in dict(theta=theta,D=D,R=R,Rhat=Rhat,tau=tau,C=C,raw_defect=R-1-D).items()},
       'Q':Q,'S':S,'DQ':DQ,'RN':RN,'CN':CN,'gnum':gnum,'gden':gden,
       'rectangles':rects,'cap_derivations':derivations,'row_vertex_determinants':determinants,
       'principal_envelope':principal,'pure_row_defect_envelope':pure_rows,
       'direct_defect_envelope':str(direct_defect),'ordinary_membership_envelope':str(membership_bound),
       'endpoint_bounds':endpoints,'auxiliary_bounds':aux,'expected_log_header':header}

CASE=re.compile(r'^pattern (\d+) nodes=(\d+) total=(\d+) defectleaves=(\d+)$',re.M)
PASS=re.compile(r'^PASS cases\[(\d+),(\d+)\) nodes=(\d+) good=(\d+) empty=(\d+) binary=(\d+) ternary=(\d+) quaternary=(\d+) defectleaves=(\d+) maxdepth=(\d+) seconds=([0-9.]+)$',re.M)
NAMES=['start','end','nodes','good','empty','binary','ternary','quaternary','defectleaves','maxdepth']

def audit_records(directory,report):
    manifest=json.loads((directory/'run_manifest.json').read_text())
    assert manifest['source_sha256']==SOURCE_SHA
    assert manifest['parameters']==list(map(str,PARAMETERS))
    assert manifest['status']=='PASS', 'The full forest is incomplete or failed; no complete certificate accepted.'
    assert manifest['ranges']==[[i,i+1] for i in range(125)]
    assert len(manifest['results'])==125
    command=manifest['compiler_command']
    assert not any('-DNDEBUG' in str(s) for s in command)
    rows=[]
    for i,rec in enumerate(sorted(manifest['results'],key=lambda r:r['start'])):
        assert (rec['start'],rec['end'],rec['returncode'])==(i,i+1,0)
        assert rec['log']==f'case_{i:03}.log'
        data=(directory/rec['log']).read_bytes();digest=hashlib.sha256(data).hexdigest()
        assert digest==rec['sha256']
        text=data.decode()
        assert text.startswith(report['expected_log_header'])
        assert not any(s in text for s in ['FAIL','NODECAP','Assertion','Segmentation','UNRESOLVED','runtime error:'])
        cases=list(CASE.finditer(text));passes=list(PASS.finditer(text))
        assert len(cases)==len(passes)==1
        ci,nn,total,df=map(int,cases[0].groups())
        assert ci==i and nn==total>0
        p=passes[0];groups=p.groups();row=dict(zip(NAMES,map(int,groups[:10])))
        assert (row['start'],row['end'])==(i,i+1)
        assert text[p.end():].strip()==''
        assert row['nodes']==nn and row['defectleaves']==df
        assert row['nodes']==sum(row[k] for k in ['good','empty','binary','ternary','quaternary'])
        assert row['nodes']==1+2*row['binary']+3*row['ternary']+4*row['quaternary']
        assert 0<=row['defectleaves']<=row['good'] and row['maxdepth']<=90
        assert row['nodes']<=20_000_000
        row.update(file=rec['log'],sha256=digest,seconds=groups[10])
        rows.append(row)
    totals={k:sum(row[k] for row in rows) for k in NAMES[2:9]}
    totals['maxdepth']=max(row['maxdepth'] for row in rows)
    assert totals['nodes']==125+2*totals['binary']+3*totals['ternary']+4*totals['quaternary']
    assert totals['nodes']==sum(totals[k] for k in ['good','empty','binary','ternary','quaternary'])
    return {'status':'COMPLETE FRESH PRIMARY PASS','case_count':125,'unresolved_cases':0,
      'parameters':PARAMETERS,'source_sha256':SOURCE_SHA,'totals':totals,'cases':rows,
      'wall_seconds':manifest['seconds'],
      'scope':'All 125 newly executed roots at supplied parameters; record audit does not replace mathematical/source correctness or constitute proof-assistant formalization.'}

def main():
    if not __debug__: raise RuntimeError("Assertions must remain enabled; do not use python -O")
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--source',type=Path,default=DEFAULT_SOURCE)
    ap.add_argument('--records',type=Path)
    ap.add_argument('--output',type=Path,default=HERE/'finite_audit.json')
    ap.add_argument('--parameters',nargs=5,type=int,default=PARAMETERS)
    a=ap.parse_args()
    globals()['PARAMETERS']=a.parameters
    report=constants(a.source)
    if a.records:report['full_execution']=audit_records(a.records,report)
    a.output.write_text(json.dumps(report,indent=2)+'\n')
    print(report['status'])
    print(json.dumps({k:report[k] for k in ['parameters','RN','CN','rectangles']},indent=2))
    print('tau=',report['values']['tau'])
    if a.records:print('COMPLETE FRESH PRIMARY PASS',report['full_execution']['totals'])
    else:print('Full execution not requested or asserted.')
if __name__=='__main__':main()

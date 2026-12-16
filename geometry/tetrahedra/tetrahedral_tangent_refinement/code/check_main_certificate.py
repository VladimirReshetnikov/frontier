#!/usr/bin/env python3
"""Exact constants, coverage, arithmetic and complete main-record audit.
Record checks do not replace rerunning the polynomial acceptance predicates.
"""
from fractions import Fraction as F
from pathlib import Path
import re,json,hashlib,argparse
BASE=Path(__file__).resolve().parent
CAPS=((625000,468499),(468499,625000),(606150,502966),(502966,606150),(587300,528658),(528658,587300),(568450,549420),(549420,568450),(549600,549600))
PREFIX="theta 13/8 D 16934/8192 R<=3528/1000 Q=2^22"
SUMMARY=re.compile(r"PASS cases\[(\d+),(\d+)\) nodes=(\d+) good=(\d+) empty=(\d+) binary=(\d+) ternary=(\d+) defectleaves=(\d+) maxdepth=(\d+) seconds=([0-9.]+)")
ROW=re.compile(r"^pattern (\d+) nodes=(\d+) total=(\d+) defectleaves=(\d+)$",re.M)
def constants():
    theta=F(13,8);D=F(16934,8192);e=D-2;q0=F(2,25)*e*e;h=e-q0
    G=2*(1-h*(3+q0)**2/3+h*h*(3+q0)-h**3)
    R=F(3528,1000)
    assert 0<e<=F(9,100) and G>theta and R**3>27*theta
    lo=[549600,568450,587300,606150];hi=[568450,587300,606150,625000]
    ws=[F(1,2),F(283,500),F(321,500),F(371,500)];small=[549420,528658,502966,468499]
    assert F(625000,10**6)==theta-1
    assert (1+F(549600,2*10**6))**2>=theta
    bins=[]
    for a,b,w,c in zip(lo,hi,ws,small):
        exact=(theta/(1+w*F(a,10**6))-1)/(1-w)
        assert exact<=F(c,10**6)
        bins.append(dict(lower=a,upper=b,weight=str(w),small_cap=c,exact_small=str(exact)))
    Q=1<<22;S=6*Q;d=16934*(Q//8192);m=6*(Q+d)
    # The looser bound C <= 2 m^3 already suffices at the main target.
    dmax=max(8*2*m**3,13*S**3);v=3*1000*dmax
    threshold=(3528*Q-1000*(Q+d))*S**3
    dbmax=max(2*1000*Q*S*m*m+threshold,4*1000*d*m*S*S)
    coeffmax=v+16*8*1000*m*S*S
    bound=16*8*dbmax+3*d*v+3*d*coeffmax
    assert 0<bound<2**127
    return dict(theta=str(theta),D=str(D),e=str(e),diagonal_gap=str(q0),h=str(h),
        strengthened_gap=str(G),gap_margin=str(G-theta),R=str(R),volume_margin=str(R**3-27*theta),
        fine_bins=bins,caps=CAPS,Q=Q,S=S,signed128_bound=str(bound),bound_bits=bound.bit_length())
def parse(path,case):
    raw=path.read_bytes();text=raw.decode();assert "FAIL" not in text
    assert PREFIX in text
    caps=re.findall(r"\((\d+),(\d+)\)/1000000",text.splitlines()[0])
    assert [tuple(map(int,x)) for x in caps]==list(CAPS)
    matches=SUMMARY.findall(text);assert len(matches)==1
    a,b,n,p,e,bi,tr,de,md=map(int,matches[0][:-1])
    assert (a,b)==(case,case+1) and md<=90 and de<=p
    assert n==1+2*bi+3*tr==p+e+bi+tr
    rows=ROW.findall(text);assert len(rows)==1
    assert tuple(map(int,rows[0]))==(case,n,n,de)
    return dict(case=case,nodes=n,proof=p,empty=e,binary=bi,ternary=tr,defect=de,maximum_depth=md,log=path.name,sha256=hashlib.sha256(raw).hexdigest())
def records(folder):
    names=list(folder.glob("cap9_case[0-9][0-9][0-9].log"))
    assert sorted(int(p.stem[-3:]) for p in names)==list(range(729))
    rows=[parse(folder/f"cap9_case{i:03d}.log",i) for i in range(729)]
    totals={k:sum(r[k] for r in rows) for k in ["nodes","proof","empty","binary","ternary","defect"]}
    totals["maximum_depth"]=max(r["maximum_depth"] for r in rows)
    assert totals["nodes"]==729+2*totals["binary"]+3*totals["ternary"]
    assert totals["nodes"]==sum(totals[k] for k in ["proof","empty","binary","ternary"])
    return dict(cases=729,unresolved=0,totals=totals,records=rows)
def equivalence(original,frozen,receipt,representative,main_zero):
    a=original.read_text();b=frozen.read_text();r=json.loads(receipt.read_text())
    def engine(x):return x[x.index("I fl("):x.index("int main(")]
    def layout(x):return x[x.index("struct Box"):x.index("I fl(")]
    assert engine(a)==engine(b) and layout(a)==layout(b)
    assert hashlib.sha256(a.encode()).hexdigest()==r["recorded_sha256"]
    assert hashlib.sha256(b.encode()).hexdigest()==r["frozen_sha256"]
    assert hashlib.sha256(engine(a).encode()).hexdigest()==r["proof_engine_sha256"]
    assert "constexpr I TN=13, TD=8, DN=16934, DD=8192, DQ=DN*(Q/DD);" in b
    assert "constexpr I RN=3528;" in b
    trace=parse(representative,0)
    for key in ["case","nodes","proof","empty","binary","ternary","defect","maximum_depth"]:
        assert trace[key]==main_zero[key]
    return dict(proof_engine_byte_identical=True,data_layout_byte_identical=True,
        recorded_sha256=r["recorded_sha256"],frozen_sha256=r["frozen_sha256"],
        proof_engine_sha256=r["proof_engine_sha256"],frozen_case0_trace_matches=True,representative=trace)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--log-dir",type=Path,default=BASE/"hybrid_1625")
    p.add_argument("--recorded-source",type=Path,default=BASE/"verify_fine_fast.cpp")
    p.add_argument("--frozen-source",type=Path,default=BASE/"verify_main_13_8.cpp")
    p.add_argument("--equivalence",type=Path,default=BASE/"source_equivalence_main.json")
    p.add_argument("--representative-log",type=Path,default=BASE/"frozen_main_case0.log")
    p.add_argument("--constants-only",action="store_true")
    args=p.parse_args();out={"constants":constants()}
    if not args.constants_only:
        out["main"]=records(args.log_dir)
        out["source_equivalence"]=equivalence(args.recorded_source,args.frozen_source,args.equivalence,args.representative_log,out["main"]["records"][0])
        out["status"]="PASS: complete 729-case main certificate and source equivalence"
    print(json.dumps(out,indent=2))

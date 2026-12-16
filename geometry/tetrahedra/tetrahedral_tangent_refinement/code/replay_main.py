#!/usr/bin/env python3
"""Run the frozen main verifier independently on every requested cap case.

Example:
  g++ -O3 -std=c++17 verify_main_13_8.cpp -o verify_main
  python3 replay_main.py --executable ./verify_main --jobs 8 --output replay_logs

The output directory must be new unless --resume is used. A partial case
range is useful for diagnostics but does not prove the universal bound.
"""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor,as_completed
from threading import Event
import argparse,json,subprocess,sys
from check_main_certificate import parse
p=argparse.ArgumentParser(description=__doc__)
p.add_argument("--executable",type=Path,required=True)
p.add_argument("--jobs",type=int,default=1)
p.add_argument("--output",type=Path,default=Path("replay_logs"))
p.add_argument("--begin",type=int,default=0)
p.add_argument("--end",type=int,default=729)
p.add_argument("--resume",action="store_true")
a=p.parse_args()
if not (0<=a.begin<a.end<=729 and a.jobs>0):p.error("Require 0<=begin<end<=729 and jobs>0")
exe=a.executable.resolve()
if not exe.is_file():p.error("Verifier executable does not exist")
if a.output.exists() and any(a.output.iterdir()) and not a.resume:p.error("Use a new output directory, or explicitly request --resume")
a.output.mkdir(parents=True,exist_ok=True)
stop=Event()
def one(case):
    if stop.is_set():return None
    path=a.output/f"cap9_case{case:03d}.log"
    if a.resume and path.exists():
        try:return parse(path,case)
        except (AssertionError,ValueError,UnicodeError):pass
    with path.open("w") as stream:
        result=subprocess.run([str(exe),str(case),str(case+1)],stdout=stream,stderr=subprocess.STDOUT)
    if result.returncode:
        stop.set();raise RuntimeError(f"Verifier failed for case {case}; inspect {path}")
    try:return parse(path,case)
    except Exception:
        stop.set();raise
records=[];failed=False
with ThreadPoolExecutor(max_workers=a.jobs) as pool:
    futures=[pool.submit(one,i) for i in range(a.begin,a.end)]
    for future in as_completed(futures):
        try:
            value=future.result()
            if value is not None:records.append(value)
        except Exception as error:
            print(str(error),file=sys.stderr);failed=True;stop.set()
        if len(records) and (len(records)%10==0 or len(records)==a.end-a.begin):
            print(f"Verified {len(records)} of {a.end-a.begin} requested cases",flush=True)
if failed or len(records)!=a.end-a.begin:raise SystemExit(1)
records.sort(key=lambda r:r["case"])
assert [r["case"] for r in records]==list(range(a.begin,a.end))
totals={k:sum(r[k] for r in records) for k in ["nodes","proof","empty","binary","ternary","defect"]}
totals["maximum_depth"]=max(r["maximum_depth"] for r in records)
assert totals["nodes"]==len(records)+2*totals["binary"]+3*totals["ternary"]
summary={"status":"full_forest_verified" if (a.begin,a.end)==(0,729) else "partial_range_verified","range":[a.begin,a.end],"cases":len(records),"totals":totals,"records":records}
(a.output/"replay_summary.json").write_text(json.dumps(summary,indent=2))
print(json.dumps({k:v for k,v in summary.items() if k!="records"},indent=2))

#!/usr/bin/env python3
"""Replay all analytic certificates and audit complete finite evidence.

This command does not run the expensive native finite traversal. The separate
finite/code/run_finite.py command performs that full reproduction.
"""
from pathlib import Path
import argparse
import json
import subprocess
import sys
import time

ROOT=Path(__file__).resolve().parents[1]


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled; do not use python -O.")
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output",type=Path,default=ROOT/"verification/replay")
    args=ap.parse_args()
    target=args.output.resolve()
    target.mkdir(parents=True,exist_ok=True)
    records=[]

    def run(name,script,*arguments):
        command=[sys.executable,str(ROOT/script),*[str(x) for x in arguments]]
        started=time.time()
        log=target/(name+".log")
        print("Checking "+name+" ...",flush=True)
        with log.open("w") as stream:
            result=subprocess.run(command,cwd=ROOT,stdout=stream,stderr=subprocess.STDOUT)
        record={"name":name,"returncode":result.returncode,"seconds":time.time()-started,
                "log":log.name}
        records.append(record)
        (target/"summary.json").write_text(json.dumps({
            "status":"RUNNING" if result.returncode==0 else "FAIL","checks":records
        },indent=2)+"\n")
        if result.returncode:
            raise RuntimeError("Verification failed: "+name+"; inspect "+str(log))
        print("PASS "+name,flush=True)

    source=ROOT/"finite/code/verify_contacts.cpp"
    for case in ("main","secondary"):
        params=ROOT/f"data/parameters_{case}.json"
        certificates=target/case
        run(case+"_analytic","code/verify_dichotomy.py",
            "--params",params,"--output",certificates)
        run(case+"_independent","code/verify_independent.py",
            "--params",params,"--certificate-directory",certificates,
            "--output",target/(case+"_independent.json"))
        run(case+"_transfer","code/verify_transfer.py",
            "--params",params,"--output",target/(case+"_transfer.json"))
        run(case+"_transfer_independent","code/verify_transfer_independent.py",
            "--case",case,"--output",target/(case+"_transfer_independent.json"))
    for name,tn,td,directory in (
            ("finite_1642",821,500,ROOT/"finite/records"),
            ("finite_1640",41,25,ROOT/"finite/inherited_1640")):
        run(name+"_arithmetic","finite/code/audit_finite_parameters.py",
            tn,td,16928,8192,"--source",source,"--output",target/(name+"_arithmetic.json"))
        run(name+"_records","finite/code/audit_records.py",
            directory,"--source",source,"--parameters",tn,td,16928,8192,16928,
            "--output",target/(name+"_records.json"))
    run("finite_1642_independent","finite/code/audit_finite_source_independent.py",
        source,target/"finite_1642_independent.json")
    run("finite_1640_independent","finite/code/audit_finite_source_independent_1640.py",
        source,target/"finite_1640_independent.json")
    summary={"status":"PASS","scope":"Both analytic theorems, scalar transfers, arithmetic and full finite record audits; native traversal not repeated","checks":records}
    (target/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    print(json.dumps({"status":"PASS","completed_checks":len(records),
                      "summary":str(target/"summary.json")},indent=2))


if __name__=="__main__":
    main()

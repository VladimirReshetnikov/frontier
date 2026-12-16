#!/usr/bin/env python3
"""Replay the archive's finite certificates and compiler checks."""
from pathlib import Path
import json,subprocess,sys,time
ROOT=Path(__file__).resolve().parent.parent

def main():
    tasks=[['verify_rectangular_hull.py'],['verify_portfolios.py'],
           ['verify_cached_schedule.py'],['verify_polynomial_space.py'],
           ['cnf_compiler.py','--verify','--output',str(ROOT/'results/compiler_checks.json')],
           ['verify_arithmetic.py']]
    rows=[]
    for args in tasks:
        start=time.monotonic()
        command=[sys.executable,str(ROOT/'code'/args[0]),*args[1:]]
        run=subprocess.run(command,cwd=ROOT,text=True,capture_output=True)
        rows.append({'checker':args[0],'exit_code':run.returncode,
                     'seconds':round(time.monotonic()-start,3)})
        print(args[0],'PASS' if run.returncode==0 else 'FAIL',flush=True)
        if run.returncode:
            print(run.stdout);print(run.stderr,file=sys.stderr)
            raise SystemExit(run.returncode)
    result={'status':'all finite checks passed','checks':rows,
            'scope':'Exact finite certificates and small compiler semantics; no full SAT backend or Lean rebuild.'}
    (ROOT/'results/replay.json').write_text(json.dumps(result,indent=2)+'\n')
    print('All finite checks passed.')
if __name__=='__main__':main()

#!/usr/bin/env python3
"""Freeze/build and execute all 125 exact root cases in disjoint processes."""
from concurrent.futures import ThreadPoolExecutor,as_completed
from pathlib import Path
import argparse,hashlib,json,subprocess,time

ROOT=Path(__file__).resolve().parent.parent
PARAMETERS=['409','250','16922','8192','16922']

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--workers',type=int,default=8)
    ap.add_argument('--output',type=Path,default=ROOT/'verification'/'replayed_finite')
    args=ap.parse_args(); assert 1<=args.workers<=125
    out=args.output.resolve();out.mkdir(parents=True,exist_ok=True)
    if any(out.iterdir()):raise SystemExit('Output must be empty; choose a fresh path.')
    src=ROOT/'finite'/'verify_contacts.cpp';exe=ROOT/'build'/'verify_contacts'
    exe.parent.mkdir(exist_ok=True)
    command=['g++','-O3','-std=c++17',str(src),'-o',str(exe)]
    subprocess.run(command,check=True)
    started=time.time()
    manifest={'source_sha256':hashlib.sha256(src.read_bytes()).hexdigest(),
      'compiler_command':command,'compiler_version':subprocess.check_output(['g++','--version'],text=True),
      'parameters':PARAMETERS,'ranges':[[i,i+1] for i in range(125)],
      'started_unix':started,'workers':args.workers,'status':'RUNNING'}
    dest=out/'run_manifest.json';dest.write_text(json.dumps(manifest,indent=2)+'\n')
    def run(i):
        log=out/f'case_{i:03}.log';ts=time.time()
        with log.open('w') as f:
            p=subprocess.run([str(exe),str(i),str(i+1),*PARAMETERS],stdout=f,stderr=subprocess.STDOUT)
        rec={'start':i,'end':i+1,'returncode':p.returncode,'log':log.name,
          'sha256':hashlib.sha256(log.read_bytes()).hexdigest(),'wall_seconds':time.time()-ts}
        print(json.dumps(rec),flush=True)
        return rec
    records=[]
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        for future in as_completed([pool.submit(run,i) for i in range(125)]):
            records.append(future.result())
            manifest['results']=sorted(records,key=lambda x:x['start'])
            manifest['seconds']=time.time()-started
            dest.write_text(json.dumps(manifest,indent=2)+'\n')
    manifest['status']='PASS' if all(r['returncode']==0 for r in records) else 'FAIL'
    manifest['seconds']=time.time()-started;dest.write_text(json.dumps(manifest,indent=2)+'\n')
    if manifest['status']!='PASS':raise SystemExit('FAIL: at least one case unresolved')
    print('All 125 cases completed; run finite/audit_fresh_records_1636.py for coverage/accounting.',flush=True)

if __name__=='__main__':main()

#!/usr/bin/env python3
"""Execute and record a complete finite contact verification at new parameters."""
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import argparse, hashlib, json, subprocess, time


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--source', type=Path, required=True)
    ap.add_argument('--output', type=Path, required=True)
    ap.add_argument('--workers', type=int, default=8)
    ap.add_argument('--parameters', nargs=5, default=['819','500','16930','8192','16930'])
    args = ap.parse_args()
    source = args.source.resolve()
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=True)
    if any(out.iterdir()):
        raise SystemExit('Use a fresh, empty output directory.')
    assert 1 <= args.workers <= 125
    exe = out / 'verify_contacts'
    build = ['g++','-O3','-std=c++17',str(source),'-o',str(exe)]
    subprocess.run(build, check=True)
    start = time.time()
    order = [0,50,75,124] + [i for i in range(125) if i not in [0,50,75,124]]
    manifest = {
        'source_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),
        'source':str(source), 'compiler_command':build,
        'compiler_version':subprocess.check_output(['g++','--version'],text=True),
        'parameters':args.parameters, 'ranges':[[i,i+1] for i in range(125)],
        'execution_order':order, 'workers':args.workers,
        'started_unix':start, 'status':'RUNNING', 'results':[]}
    target = out / 'run_manifest.json'
    target.write_text(json.dumps(manifest, indent=2)+'\n')

    def run(i):
        log = out / f'case_{i:03}.log'
        ts = time.time()
        with log.open('w') as f:
            r = subprocess.run([str(exe),str(i),str(i+1),*args.parameters],
                               stdout=f, stderr=subprocess.STDOUT)
        return {'start':i, 'end':i+1, 'returncode':r.returncode,
                'log':log.name, 'sha256':hashlib.sha256(log.read_bytes()).hexdigest(),
                'wall_seconds':time.time()-ts}

    records = []
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures = {pool.submit(run,i):i for i in order}
        for f in as_completed(futures):
            if f.cancelled():
                continue
            rec = f.result()
            records.append(rec)
            print(json.dumps(rec), flush=True)
            manifest['results'] = sorted(records,key=lambda r:r['start'])
            manifest['seconds'] = time.time()-start
            if rec['returncode'] != 0:
                manifest['status'] = 'FAIL'
                for pending in futures:
                    pending.cancel()
            target.write_text(json.dumps(manifest,indent=2)+'\n')
    if len(records)==125 and all(r['returncode']==0 for r in records):
        manifest['status']='PASS'
    else:
        manifest['status']='FAIL'
    manifest['seconds']=time.time()-start
    target.write_text(json.dumps(manifest,indent=2)+'\n')
    print(json.dumps({'status':manifest['status'],'completed':len(records),
                     'wall_seconds':manifest['seconds']}),flush=True)
    if manifest['status'] != 'PASS':
        raise SystemExit(1)


if __name__=='__main__':
    main()

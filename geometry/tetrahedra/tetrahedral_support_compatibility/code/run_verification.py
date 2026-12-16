#!/usr/bin/env python3
"""Replay the eight disjoint ranges used in the complete certificate.

First compile code/verify.cpp as ./verify.  This driver creates fresh logs,
checks every subprocess exit status, and runs the exact record audit.
"""
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import argparse
import subprocess
import sys

ROOT=Path(__file__).resolve().parents[1]
RANGES=[(0,16),(16,32),(32,48),(48,64),(64,80),(80,96),(96,112),(112,125)]

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--jobs',type=int,default=8)
    ap.add_argument('--executable',type=Path,default=ROOT/'verify')
    ap.add_argument('--output',type=Path,default=ROOT/'verification'/'replayed')
    args=ap.parse_args()
    if not 1<=args.jobs<=8:ap.error('--jobs must be between 1 and 8')
    exe=args.executable.resolve()
    if not exe.is_file():ap.error('Compile code/verify.cpp first')
    args.output.mkdir(parents=True,exist_ok=True)
    if any(args.output.glob('cert1621_*.log')):
        ap.error('Use a fresh output directory; existing certificate logs are preserved')
    def run(r):
        a,b=r;p=args.output/f'cert1621_{a}_{b}.log'
        with p.open('w') as out:
            result=subprocess.run([str(exe),str(a),str(b)],stdout=out,stderr=subprocess.STDOUT)
        if result.returncode:raise RuntimeError(f'Incomplete range [{a},{b}); see {p}')
        return r
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        for job in as_completed([pool.submit(run,r) for r in RANGES]):
            a,b=job.result();print(f'Completed [{a},{b})',flush=True)
    subprocess.run([sys.executable,str(ROOT/'code'/'audit_records.py'),
                    '--directory',str(args.output),
                    '--output',str(args.output/'summary.json')],check=True)
    print('All 125 cases and the record audit passed.')

if __name__=='__main__':main()

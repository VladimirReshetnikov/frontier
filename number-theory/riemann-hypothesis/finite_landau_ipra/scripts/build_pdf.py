#!/usr/bin/env python3
"""Build the complete report using the caller's installed LaTeX environment."""
from pathlib import Path
import argparse
import subprocess

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--pdflatex',default='pdflatex')
    ap.add_argument('--passes',type=int,default=3)
    args=ap.parse_args()
    root=Path(__file__).resolve().parent.parent
    logs=[]
    for i in range(args.passes):
        result=subprocess.run([args.pdflatex,'-no-shell-escape','-interaction=nonstopmode',
          '-halt-on-error','finite_landau_ipra.tex'],cwd=root,text=True,
          stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
        logs.append(f'PASS {i+1}\n'+result.stdout)
        (root/'verification').mkdir(exist_ok=True)
        (root/'verification/pdf_build.log').write_text('\n'.join(logs))
        if result.returncode:
            print(result.stdout[-10000:])
            raise SystemExit(result.returncode)
    print(root/'finite_landau_ipra.pdf')

if __name__=='__main__':main()


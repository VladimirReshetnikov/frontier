#!/usr/bin/env python3
"""Build the included paper using an installed TeX engine."""
from pathlib import Path
import argparse
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--engine", choices=["auto", "tectonic", "latexmk", "pdflatex"], default="auto")
args = parser.parse_args()
engine = args.engine
if engine == "auto":
    engine = next((e for e in ("tectonic", "latexmk", "pdflatex") if shutil.which(e)), "")
if not engine or not shutil.which(engine):
    raise SystemExit("Install Tectonic or a configured TeX Live/MiKTeX installation first.")
tex = "summary_complexity.tex"
if engine == "tectonic":
    commands = [[engine, "--keep-logs", "--keep-intermediates", tex]]
elif engine == "latexmk":
    commands = [[engine, "-pdf", "-interaction=nonstopmode", "-halt-on-error", tex]]
else:
    commands = [[engine, "-interaction=nonstopmode", "-halt-on-error", tex]] * 3
logdir = ROOT / "verification"
logdir.mkdir(exist_ok=True)
with (logdir / "build.log").open("w") as log:
    for command in commands:
        result = subprocess.run(command, cwd=ROOT, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        log.write("Command: " + " ".join(command) + "\n")
        log.write(result.stdout)
        if result.returncode:
            print(result.stdout, file=sys.stderr)
            raise SystemExit(result.returncode)
pdf = ROOT / "summary_complexity.pdf"
if not pdf.is_file() or pdf.stat().st_size == 0:
    raise SystemExit("Compiler returned without a nonempty PDF.")
print(f"Built {pdf.name} ({pdf.stat().st_size:,} bytes) with {engine}.")
print("Build output: verification/build.log")

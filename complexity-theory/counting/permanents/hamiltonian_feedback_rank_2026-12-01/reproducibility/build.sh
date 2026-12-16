#!/bin/sh
set -eu
research_root=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
cd "$research_root"
python3 reproducibility/verify.py > /dev/null
cd "../block_local_hamiltonian_2026-12-02"
for pass in 1 2 3; do
  pdflatex -interaction=nonstopmode -halt-on-error paper.tex
done

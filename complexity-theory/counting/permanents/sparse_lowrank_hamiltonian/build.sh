#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
python3 verify.py | tee verification.txt
cd "../block_local_hamiltonian_2026-12-02"
for pass in 1 2 3; do
  pdflatex -interaction=nonstopmode -halt-on-error paper.tex
done

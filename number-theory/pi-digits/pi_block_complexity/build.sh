#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
if command -v tectonic >/dev/null 2>&1; then
  tectonic --keep-logs pi_block_complexity.tex
elif command -v latexmk >/dev/null 2>&1; then
  latexmk -pdf -interaction=nonstopmode -halt-on-error pi_block_complexity.tex
else
  pdflatex -interaction=nonstopmode -halt-on-error pi_block_complexity.tex
  pdflatex -interaction=nonstopmode -halt-on-error pi_block_complexity.tex
fi

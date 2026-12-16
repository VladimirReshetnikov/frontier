#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
python3 code/build_figures.py
if command -v pdflatex >/dev/null 2>&1; then
  pdflatex -interaction=nonstopmode -halt-on-error zeta_selection.tex
  pdflatex -interaction=nonstopmode -halt-on-error zeta_selection.tex
  pdflatex -interaction=nonstopmode -halt-on-error zeta_selection.tex
elif command -v tectonic >/dev/null 2>&1; then
  tectonic zeta_selection.tex --keep-logs
else
  echo "Install TeX Live (pdflatex) or Tectonic to rebuild the PDF." >&2
  exit 1
fi

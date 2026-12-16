#!/usr/bin/env bash
set -euo pipefail

report_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
cd -- "$report_dir"
mkdir -p checks

python3 code/verify.py

if [[ ! -f figures/overlap_geometry.pdf ]]; then
    python3 code/plot_geometry.py
fi

if command -v tectonic >/dev/null 2>&1; then
    tectonic -k --keep-logs pi_smooth_radices.tex
elif command -v latexmk >/dev/null 2>&1; then
    latexmk -pdf -interaction=nonstopmode -halt-on-error pi_smooth_radices.tex
else
    printf '%s\n' 'PDF compilation requires tectonic or latexmk with the standard TeX packages.' >&2
    exit 1
fi

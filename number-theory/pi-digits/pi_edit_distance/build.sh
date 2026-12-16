#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
if command -v tectonic >/dev/null 2>&1; then
  tectonic pi_edit_distance.tex
else
  latexmk -pdf -interaction=nonstopmode -halt-on-error pi_edit_distance.tex
fi

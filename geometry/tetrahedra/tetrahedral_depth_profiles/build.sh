#!/bin/sh
set -eu
if command -v tectonic >/dev/null 2>&1; then
  tectonic -X compile tetrahedral_depth_profiles.tex
else
  pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_depth_profiles.tex
  pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_depth_profiles.tex
fi

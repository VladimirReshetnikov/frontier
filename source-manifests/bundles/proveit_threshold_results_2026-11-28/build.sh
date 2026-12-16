#!/usr/bin/env bash
set -euo pipefail
research_root="$(CDPATH='' cd -- "$(dirname -- "$0")" && pwd)"
for paper_name in orthogonal_poisson prime_sampling; do
  (
    cd "$research_root/$paper_name"
    latexmk -pdf -interaction=nonstopmode -halt-on-error "$paper_name.tex"
  )
done

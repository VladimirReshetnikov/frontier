#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
python3 finite_demo.py
latexmk -pdf -interaction=nonstopmode -halt-on-error universal_bullseye.tex
sha256sum \
  universal_bullseye.tex \
  universal_bullseye.pdf \
  README.md \
  NOVELTY_AND_SCOPE.md \
  proof_audit.md \
  finite_demo.py \
  finite_demo.json \
  finite_demo_bullseye.png \
  finite_demo_translation_region.png \
  > SHA256SUMS
printf 'Build and verification completed.\n'

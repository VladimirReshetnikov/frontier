#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
python3 checks.py > checks.txt
latexmk -pdf -interaction=nonstopmode -halt-on-error pi_weighted_blocks.tex

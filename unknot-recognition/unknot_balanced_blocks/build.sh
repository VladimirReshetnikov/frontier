#!/bin/sh
set -eu
cd "$(dirname "$0")"
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error unknot_balanced_blocks.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error unknot_balanced_blocks.tex

#!/bin/sh
set -eu
cd "$(dirname "$0")/../eth_balanced_packing"
mkdir -p build
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -output-directory=build report.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -output-directory=build report.tex
cp build/report.pdf report.pdf

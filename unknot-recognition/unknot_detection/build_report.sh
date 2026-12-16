#!/bin/sh
set -eu
cd "$(dirname "$0")"
latexmk -pdf -pdflatex='pdflatex -no-shell-escape %O %S' -interaction=nonstopmode -halt-on-error unknot_detection_report.tex

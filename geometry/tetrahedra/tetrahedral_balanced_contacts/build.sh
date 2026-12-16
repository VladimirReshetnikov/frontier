#!/usr/bin/env sh
set -eu
cd "$(dirname "$0")"
pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_balanced_contacts.tex
pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_balanced_contacts.tex

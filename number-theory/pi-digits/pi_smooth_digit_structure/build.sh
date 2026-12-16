#!/usr/bin/env bash
set -euo pipefail
package_dir="$(cd -- "$(dirname -- "$0")" && pwd)"
cd -- "$package_dir"
mkdir -p build
rm -f build/pi_smooth_digit_structure.pdf
if command -v tectonic >/dev/null 2>&1; then
    tectonic --keep-logs --keep-intermediates --outdir build pi_smooth_digit_structure.tex
elif command -v pdflatex >/dev/null 2>&1; then
    pdflatex -interaction=nonstopmode -halt-on-error -file-line-error -output-directory=build pi_smooth_digit_structure.tex
    pdflatex -interaction=nonstopmode -halt-on-error -file-line-error -output-directory=build pi_smooth_digit_structure.tex
else
    printf '%s\n' 'Install Tectonic or a LaTeX distribution providing pdflatex.' >&2
    exit 127
fi
if [[ ! -s build/pi_smooth_digit_structure.pdf ]]; then
    printf '%s\n' 'The compiler did not produce a nonempty PDF.' >&2
    exit 1
fi
if command -v pdfinfo >/dev/null 2>&1; then
    pdfinfo build/pi_smooth_digit_structure.pdf >/dev/null
fi
cp build/pi_smooth_digit_structure.pdf pi_smooth_digit_structure.pdf

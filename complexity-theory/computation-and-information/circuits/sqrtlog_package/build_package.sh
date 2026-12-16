#!/bin/sh
# Rebuilds the PDF, the checksums and the zip archive next to this directory.
set -e
cd "$(dirname "$0")"
latexmk -pdf -halt-on-error -interaction=nonstopmode paper.tex >/dev/null 2>&1
rm -f paper.aux paper.fdb_latexmk paper.fls paper.log paper.out
rm -rf code/__pycache__
find . -type f ! -name SHA256SUMS | sort | sed 's|^\./||' | xargs sha256sum > SHA256SUMS
cd ..
rm -f sqrtlog_package.zip
zip -q -r sqrtlog_package.zip sqrtlog_package
echo "built $(pwd)/sqrtlog_package.zip"

THREE EXACT SPARSE-SUPPORT SIZES OVER ONE FIXED CUBIC FIELD

report.tex / report.pdf   The theorem, digit-cut proof, and ramified examples.
replay.js / results.json  Exact arithmetic, 20 lifts, concrete weight windows,
                          and 11,757 alphabet diagnostics.
audit.py / audit.txt      Independent lift, factorial valuation, primality,
                          and reduced-form checks.
SHA256SUMS                File integrity.

  node replay.js | diff -u results.json -
  python3 audit.py | diff -u audit.txt -
  sha256sum -c SHA256SUMS

Requires Node.js and Python 3; no dependencies. Build the PDF with
pdflatex report.tex (twice). The paper applies to every nonzero power.
No GRH assumption or Lean formalization is used.

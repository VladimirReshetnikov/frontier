FIXED BLOCKS OF POWERS: -432 AND -1323
=====================================

report.tex / report.pdf   Written proof with source references.
replay.js                 Exact coefficient and finite-gap certificates.
results.jsonl             Complete default replay output.
class-polynomials.json    Pinned coefficients in ascending order.
audit.py / audit.txt      Independent quadratic product, Gaussian rank,
                          and Bareiss determinant checks of the root digits.
prerequisites/            Prior paper proofs and exact replays, including
                          the -1323 width-64 and span-768 results and the
                          3-adic and 2-adic residue classifications.
SHA256SUMS                Archive integrity list.

  node replay.js > new-results.jsonl
  diff -u results.jsonl new-results.jsonl
  python3 audit.py | diff -u audit.txt -
  sha256sum -c SHA256SUMS

Node.js with BigInt and Python 3.10 or later suffice. The full Node
replay took about 49 seconds in the verification environment.
Use node replay.js --local to skip the width sweep or pass a width
from 65 to 128 to run a smaller sweep. The auxiliary Python audit
expects the supplied full-width transcript. The TeX builds with
pdflatex report.tex (twice).

Both unrestricted rational six-term questions remain open.
No Lean formalization is claimed.

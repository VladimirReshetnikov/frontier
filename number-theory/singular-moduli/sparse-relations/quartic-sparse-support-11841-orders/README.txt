FIVE TERMS OVER RELATIVE QUARTIC FIELDS

report.tex / report.pdf  Theorem and proof, including the quintic over -119
                         and the noncyclic class group over -1356.
replay.js                Exact BigInt interval proof certificate.
primary.jsonl            Complete q-series replay.
audit.jsonl              Complete q-product replay.
census.csv               Coverage and finite counts for each class number.
verify.py                Reconciliation of both logs with the census.
quintic-witness.json     Exact class polynomial and explicit factors at -119.
SHA256SUMS               File integrity hashes.

Complete replay (Node.js 24 tested, no external JavaScript packages):
  node replay.js > series-new.jsonl
  node replay.js --audit > product-new.jsonl
  node replay.js --example-witness | diff -u quintic-witness.json -
  diff -u primary.jsonl series-new.jsonl
  diff -u audit.jsonl product-new.jsonl
  python3 verify.py series-new.jsonl product-new.jsonl
  sha256sum -c SHA256SUMS

A short test: node replay.js --class-number 18
Add --audit to switch modular-function evaluation and determinant formula.
The two full modes each verify 11,841 orders. The "finite_orbits" and
"small_minors" columns include the original and translated residual cases.
Proof inputs are standard classical complex multiplication, Watkins's
unconditional fundamental-discriminant bounds, and exact finite checks.
The source builds with pdflatex report.tex (twice).
The proof is not Lean-formalized.

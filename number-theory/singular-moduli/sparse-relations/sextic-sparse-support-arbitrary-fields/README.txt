SPARSE RELATIONS OVER ARBITRARY COEFFICIENT FIELDS AT CLASS NUMBER SIX

report.tex / report.pdf   Statement and proof, including explicit -87 factors.
replay.js / results.json  Exact BigInt interval certificate and audit.
prerequisites/            Earlier coefficient field census and its bundled
                          rational census and local-rank dependencies.
SHA256SUMS                File integrity hashes.

To verify (Node.js 24 tested; no npm dependencies):
  node replay.js | diff -u results.json -
  sha256sum -c SHA256SUMS

The subgroup count covers all intersections with the ring class field.
The root certificate covers all 101 orders, 404 root representatives,
and 180 small minors, with two independent formulas for the modular
expansion and the finite exceptional determinants. For -87 it also
reconstructs the class polynomial from CM intervals and checks an
explicit factorization over a cubic field. Factor arrays in results.json
are in ascending powers of X, with entries in ascending powers of T.
TeX source builds with pdflatex report.tex (twice).

The quadratic-subfield rank and the 95 rational endpoints come from
the bundled prior proofs. The present proof settles the earlier
"four or five" question over the other conjugate cubic fields: five.
The remaining six unrestricted rational questions are not settled.
This is an unconditional paper proof, not a Lean formalization.

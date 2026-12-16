IRRATIONAL DENSITIES FOR FACTORIAL CUTS AND TWO FIXED CUBIC FIELDS

report.tex / report.pdf   Complete paper proof, including the conductor-32
                          example and the unconditional use of Yu's bound.
replay.js / results.json  Exact density enclosures and numerical diagnostics.
layers.csv                Scalar radii, new residue digits, and conditional
                          counts through layer 100.
audit.py / audit.txt      Independent factorial valuations, exact fraction
                          reconciliation, and checks of the conductor-32 forms.
SHA256SUMS                Integrity hashes.

  node replay.js | diff -u results.json -
  python3 audit.py | diff -u audit.txt -
  sha256sum -c SHA256SUMS

The paper builds with two pdflatex passes. No external code packages are
required. The densities are for the stated certificates, not assertions
that the uncertified cases fail. No GRH assumption or Lean proof is used.

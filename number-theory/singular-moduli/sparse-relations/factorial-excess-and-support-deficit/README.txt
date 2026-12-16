EQUAL LAWS FOR FACTORIAL ROOT-CAP EXCESS AND SUPPORT-CERTIFICATE DEFICIT

report.tex / report.pdf   Proof and CM applications, with source links.
replay.js / results.txt   Exact residue counts and rational density enclosures,
                          plus full weight-array and direct period checks.
audit.py / audit.txt      Independent direct factorial-weight audit of examples
                          and the first-layer binomial carry formula.
prerequisites/            Prior fixed-cubic density paper and its replay.
SHA256SUMS                File integrity checks.

  node replay.js | diff -u results.txt -
  python3 audit.py | diff -u audit.txt -
  sha256sum -c SHA256SUMS

Tested with Node.js 24 and Python 3, with no external packages.
The TeX builds with two pdflatex passes.
The distribution is for the certificate, not the actual minimum support
when the certificate has nonzero loss. No GRH assumption or Lean proof.

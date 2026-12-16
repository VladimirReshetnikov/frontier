COEFFICIENT-FIELD CENSUS FOR DEGREE-SIX SINGULAR MODULI
=====================================================

report.tex / report.pdf  Written proofs, including other cubic fields.
coefficient-fields.csv   Complete census of 101 orders and their subfields.
class-polynomials.json   Pinned class polynomials for the three new cases.
replay.js / results.jsonl   Exact cubic lifts, chart and minor checks,
                            and quadratic character/census verification.
audit.py / audit.txt     Independent three-factor-product and table checks.
rational-orders.csv      Earlier rational census, used in the audit.
prerequisites/           Proof archives for the 95 rational endpoints and
                         previous quadratic endpoints at -87,-432,-1323.
                         The last two are in the translated-blocks archive
                         (the -1323 proof is in its prerequisites).
SHA256SUMS               File integrity checks.

Replay with Node.js (BigInt) and Python 3.10 or later:

  node replay.js | diff -u results.jsonl -
  node replay.js --csv | diff -u coefficient-fields.csv -
  python3 audit.py | diff -u audit.txt -
  sha256sum -c SHA256SUMS

Class-polynomial coefficients are in ascending order. The rational
minimum column gives the uniform result for every nonzero power:
6_or_7 means that this census does not distinguish six from seven;
additional results for special powers may be known.
The TeX builds with pdflatex report.tex (twice).

These are written proofs with exact executable certificates, not
Lean formalizations. The six unrestricted rational cases remain open.

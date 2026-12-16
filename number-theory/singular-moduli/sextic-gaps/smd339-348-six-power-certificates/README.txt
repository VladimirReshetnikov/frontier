SIX POWERS AT DISCRIMINANTS -339 AND -348
========================================

report.pdf / report.tex   Written proofs, statements and source references.
class-polynomials.json    Exact coefficients in ascending order (as strings).
replay.js                 No-dependency exact residue and all-lift certificate.
residue-results.jsonl     Output of replay.js (three local tests, then CRT).
span.cpp                  Two-prime projective-quotient span certificate.
span-exceptions.txt       All first-prime exceptions; one row per support.
                          Format: order-index a b c e f. The leading exponent
                          is zero; order-index 0 is -339 and 1 is -348.
span-summary.txt          Span replay counters.
audit_span.py             Independent subset-expansion determinant checks.
audit-span.txt            Independent audit output.
SHA256SUMS                Archive member integrity list.

Replay (Node.js with BigInt, C++17, and Python 3.10 or later):

  node replay.js > new-residue-results.jsonl
  diff -u residue-results.jsonl new-residue-results.jsonl
  g++ -O3 -std=c++17 -Wall -Wextra span.cpp -o span
  ./span > span-exceptions.txt 2> span-summary.txt
  python3 audit_span.py

The modular computations are exact. Both unrestricted cases remain open.
No Lean formalization is included. The TeX uses geometry, amsmath, amssymb,
booktabs and hyperref. Build with pdflatex report.tex (twice).

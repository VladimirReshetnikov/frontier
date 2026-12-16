SIX POWERS WITH AN ARBITRARY GAP
================================

report.pdf / report.tex     Statement and proof.
blocks.js                   Cubic factorization, pair/quartet cases, triples.
outliers.js                 Both two-sided outlier theorems.
blocks-results.jsonl        Exact replay result for blocks.js, including
                            the doubled cubic coordinates and all fallbacks.
outliers-results.jsonl      Exact replay result for outliers.js.
audit.py / audit.txt        Independent cubic product and interval census.
prerequisites/              Earlier proof and replay archives. The 3-adic
                            valuations are inputs for both scripts; the
                            -1323 span-768 theorem is an input for blocks.js.
SHA256SUMS                  Archive member integrity list.

Replay (Node.js with BigInt, Python 3.10 or later):

  node blocks.js > new-blocks.jsonl
  node outliers.js > new-outliers.jsonl
  diff -u blocks-results.jsonl new-blocks.jsonl
  diff -u outliers-results.jsonl new-outliers.jsonl
  python3 audit.py
  sha256sum -c SHA256SUMS

The default widths prove the reported bounds; optional arguments choose
smaller triple width (blocks.js) or smaller five-exponent span (outliers.js).
See prerequisite READMEs for the earlier exact stencil and span replays.
The TeX builds with standard LaTeX packages via pdflatex report.tex (twice).

The arithmetic is exact. These are paper proofs with executable checks.
Neither unrestricted rational six-term question is resolved.

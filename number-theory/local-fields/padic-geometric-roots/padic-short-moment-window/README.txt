A short moment window for exact sparse p-adic root counts
29 November 2026

report.pdf / report.tex: proof of the exact algorithms.
replay.py: dependency-free Python 3 implementation and regressions.
checks.txt: output of python -u replay.py.

API examples:
  from fractions import Fraction
  from replay import fixed, fixed_counts, global_max
  fixed([0, 1, 3, 4, 5, 6, 7, 8], 2, Fraction(2))
  fixed_counts({0: 2**20 - 7, 1: 7}, 2, Fraction(2))
  global_max(2, 32, Fraction(2))

The fixed_counts input keys are exponent representatives, with distinct
lifts understood if a residue appears more than once. global_max returns
(maximum, states discovered, number of initial variables, truncation degree).
These are counts of geometric roots in the specified closed disk.
The proof is not formalized in Lean.

Compile the source using pdflatex report.tex.
Verify the archive contents with sha256sum -c SHA256SUMS.

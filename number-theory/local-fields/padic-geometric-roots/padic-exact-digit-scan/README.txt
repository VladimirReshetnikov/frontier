Exact sparse p-adic maxima by a digit scan
========================================
report.tex / report.pdf contain the unconditional proof of the range
2 <= t <= p^(p+2)-p+1 at depth p/(p-1), the larger-gap tests, and
the compressed witness construction. The earlier all-boundary dilation
theorem transfers the results to all closed cyclotomic boundaries.
The proofs are written, not Lean-formalized.

Run python3 verify.py with the standard library. It checks the short
digit scan, compressed homogeneous coefficients and modular lifting,
and the example at 285,311,670,611 terms. See replay-results.txt.

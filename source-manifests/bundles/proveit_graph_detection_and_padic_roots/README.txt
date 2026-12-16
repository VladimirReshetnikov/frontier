TWO RESULTS FROM PROVEIT
Research manuscripts • 29 November 2026

1. symplectic_girth/paper.pdf — Detecting symplectic dependence on sparse graphs
   Theorem 2.1 and Corollary 2.4 answer the fixed-graph higher-order
   question left open in the ProveIt cycle-information paper. Theorem 3.1
   gives the optimal testing curve on all bounded-degree observation
   graphs of polynomial size in the ambient cardinality. Sections 4 and
   5 treat one-bit observations and a connected ring of hexagons.

2. fewnomial/paper.pdf — Sparse polynomials at the p-adic exponential boundary
   A truncated binomial polynomial with a progression of exponents and one
   exceptional exponent maximizes every inner-disk count simultaneously.
   Section 2 determines explicit tame and wild irreducible factors.
   Section 3 proves the sharp fixed-prime upper limit of roots per term.

Both papers contain proofs, sources, qualifications, and open questions.
Their conclusions are unconditional. The finite checks supplement the
arguments. Neither manuscript has been independently peer reviewed or
formalized in Lean. The pinned ProveIt revision used in both papers is
ef7dd0cf7be1ded73d26ec52e8b00e030a50c792.

REPRODUCTION

Each paper compiles with a standard LaTeX installation. From either
manuscript directory, run twice:
  pdflatex -halt-on-error paper.tex
The main manuscript includes fixed.tex, growing.tex, bits.tex and examples.tex.
The companion's paper.tex is self-contained.

From symplectic_girth/ run:
  python3 verify.py
  python3 verify_bits.py
Their outputs are checks.txt and bit_checks.txt respectively.

From fewnomial/ run:
  python3 verify.py
Its output is checks.txt. All three programs use the Python standard library.

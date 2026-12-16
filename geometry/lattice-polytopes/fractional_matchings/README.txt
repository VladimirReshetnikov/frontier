Fractional perfect matchings and Ehrhart numerators
29 November 2026

fractional_matchings.pdf   Seven-page paper with proofs and references.
fractional_matchings.tex   Standalone LaTeX source, including the diagram.
check_formula.py           Exact finite checks using the Python 3 standard library.
check_results.txt          Output of the supplied program.

To rebuild the paper from an ordinary TeX Live installation, run
  pdflatex fractional_matchings.tex
  pdflatex fractional_matchings.tex

To reproduce the finite checks, run
  python3 check_formula.py

The unsigned calculation compares bipartite-matching feasibility on induced
supports with lattice-point counts obtained from the half-integral polar.
It checks the refined counts through doubled height 2n on all loop-optional
graphs of dimension at most four. An independent determinant-based hull
oracle also checks integer dilations when n is at most three. The signed
calculation counts every lattice point with its possible sign choices.
The printed runtime can vary. The dimension-independent proof is in the paper.

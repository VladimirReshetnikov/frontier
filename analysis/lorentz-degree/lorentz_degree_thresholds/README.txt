The exact Lorentz degree of a scaled Chebyshev family

Read lorentz_degree.pdf for the ten-page manuscript. Theorem 1 gives
the exact eventual integer degree. Theorem 3 gives the two-parameter
limit. Theorem 6 and Corollary 7 describe algebraic independence and
joint equidistribution under rational changes of the dilation.

Files

  lorentz_degree.tex       LaTeX source
  lorentz_degree.pdf       Compiled manuscript
  coefficient_profile.pdf  Vector figure used by the LaTeX source
  verify.py                Exact rational and integer checks (Python 3.10+)
  verification.txt         Captured verifier output
  plot_profile.py          Optional figure rebuild (Python and matplotlib)

From this directory, compile the paper with

  pdflatex lorentz_degree.tex
  pdflatex lorentz_degree.tex

The figure is included, so matplotlib is only needed to redraw it.
The exact verifier has no third-party dependencies. Run

  python3 verify.py

The verifier bounds the critical constant and the bounded correction,
checks the endpoint estimates, and tests all signs at two consecutive
degrees for 67 even polynomial degrees. The analytic proof handles
arbitrarily large degrees and does not rely on extrapolation.

The ProveIt source is pinned to f35a6fac9d9d96f4bf929dbf7569bc0c8dd96278
in the manuscript references.

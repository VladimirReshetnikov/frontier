Recovering the surcomplex plane from an unlabelled distance graph
Research manuscript for Vladimir Reshetnikov, 12 December 2026

Contents
  surcomplex_distance_graphs.pdf   Compiled paper, 29 pages
  surcomplex_distance_graphs.tex   Self-contained source, including the diagrams
  checks.py                        Exact finite checks
  checks.txt                       Expected output from the checks

Reading guide
  Page 2 states the three main results. Sections 2 through 6 give the
  geometric proof and finite tests over real closed fields. Sections 7
  and 8 treat the natural monomial graph, with and without the lattice.
  Sections 9 and 10 construct the special distance class that forces
  exact isometries. Sections 11 and 12 cover a single distance and the
  two-direction test for area-preserving matrices. Section 13 gives the
  comparisons, checks and open questions.

Building
  Use a recent TeX Live distribution with pdfLaTeX and TikZ.
  Run the following command three times to resolve references and contents.

  pdflatex -interaction=nonstopmode -halt-on-error surcomplex_distance_graphs.tex

  The bibliography is embedded in the source. No external graphics,
  BibTeX run, shell escape or network access is needed.

Reproducing the finite checks
  Run python3 checks.py with Python 3.10 or newer and SymPy installed.
  The included output was generated with SymPy 1.14.0. Use assertions
  (do not invoke Python with -O). The checks test finite reductions and
  examples. The general results are argued in the manuscript and have
  not been independently refereed or formally verified.

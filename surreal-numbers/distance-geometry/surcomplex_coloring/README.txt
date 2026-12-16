Coloring the surcomplex plane at separated scales
Research manuscript prepared for Vladimir Reshetnikov
12 December 2026

Contents
  surcomplex_coloring.pdf    Compiled paper, 30 pages
  surcomplex_coloring.tex    Self-contained LaTeX source with TikZ figures
  checks.py                  Optional finite calculations
  checks.txt                 Recorded output of the calculations
  README.txt                 This guide

Reading guide
  Theorems A to D state the main claims. Sections 3 through 6 give the
  proof of the finite-target theorem and the analytic construction.
  Section 7 gives the numerical consequences. The countable list coloring
  construction in Section 8 can be read independently. Section 9 treats
  rotation-invariant positive definite functions. Section 10 discusses
  the scope of the proofs, the finite tests and open questions.

Rebuilding the PDF
  Extract all files to a working directory. Use a current TeX Live
  distribution with pdfLaTeX, Latin Modern, TikZ and the standard LaTeX
  packages listed in the preamble. In that directory run the following
  command three times to resolve the contents, references and bookmarks.

  pdflatex -interaction=nonstopmode -halt-on-error surcomplex_coloring.tex

  All bibliography entries and figure descriptions are in the source.

Reproducing the finite checks
  Use Python 3 with SymPy. The recorded run used SymPy 1.14.0.

  python3 checks.py

  The script checks selected polynomial identities, determinants,
  an example of a four-chromatic moving graph, and the table of bounds.
  The proofs of the general results are in the manuscript and rely
  on the external inputs identified there. The argument for a single
  graph requiring at least 25 colors is existential. The archive gives
  neither its vertex list nor a numerical threshold for the distance ratio.

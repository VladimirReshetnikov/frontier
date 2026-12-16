Automatic rigidity in the surcomplex plane
Finite edge tests, global symmetries and the complexity of realization
Research manuscript for Vladimir Reshetnikov, 12 December 2026

Contents

  surcomplex_rigidity.pdf   33-page paper
  surcomplex_rigidity.tex   Complete LaTeX source with diagrams and references
  midpoint.edges            The 339-vertex, 731-edge test of Proposition 3.3
  verify.py                 Exact finite checks and graph generator
  verification.txt          Expected standard output from the checks

Reading guide

  Pages 2-3 give Theorems A-D. The first main result removes the
  injectivity hypothesis of the preceding paper. The geometric proof
  on pages 4-10 is self-contained. Only the special application to
  D_* at the end of Corollary 4.5 uses the prior construction.
  For the positive field interpretation see Section 5.
  For extending configurations to symmetries see Section 6, especially
  Theorem 6.4 and Corollary 6.6 on prescribed infinitesimal changes.
  For certificate size, stabilization and computational complexity
  see Sections 7-10. Theorem E on page 29 treats fixed pins and
  arbitrary sets of constraints. Section 12 gives context, the scope
  of the checks and six open questions.

Build

  Use a current TeX Live or MiKTeX distribution with the packages
  listed in the preamble, including Latin Modern and TikZ. Run

    pdflatex -interaction=nonstopmode -halt-on-error surcomplex_rigidity.tex
    pdflatex -interaction=nonstopmode -halt-on-error surcomplex_rigidity.tex
    pdflatex -interaction=nonstopmode -halt-on-error surcomplex_rigidity.tex

  No external images, BibTeX, Python or shell escape are needed to
  typeset the paper.

Supplementary checks

  Use Python 3.10+ with SymPy (tested with SymPy 1.14.0). Run

    python3 verify.py

  Leave assertions enabled. This regenerates midpoint.edges alongside
  the script. Each non-comment line in that file is a pair of distinct
  zero-based vertex numbers specifying an undirected edge. There are
  no required nonedges. A successful drawing is a homomorphism, so
  nonadjacent vertices may coincide. Vertices 0, 1 and 2 are the
  ordered terminals. In the monomial plane a drawing with prescribed
  terminals exists if and only if terminal 1 is the midpoint of 0 and 2,
  i.e. twice its position equals the sum of positions 0 and 2.

  The checks concern finite calculations only. The proofs are
  mathematical arguments in the paper, without formal certification.

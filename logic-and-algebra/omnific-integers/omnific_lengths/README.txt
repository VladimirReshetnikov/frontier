HOW MANY SHEARS MAKE A MATRIX?
Sharp length bounds and countable images over the omnific integers
Omnific integers, paper V | 12 December 2026

Start with omnific_lengths.pdf. Pages 2 and 3 introduce the main ideas.
The sharp bounds are on page 5. Sections 4 and 8 give the four-shear
example and the ordinary polynomial case. Sections 10 through 13 develop
the two-row retractions and commutator lengths. Section 15 lists the scope
and remaining questions.

The file omnific_lengths.tex includes its bibliography and both diagrams.
Use a current TeX Live installation with the usual AMS and LaTeX extra
packages, Latin Modern, microtype, TikZ and tikz-cd. In this directory run

    pdflatex -interaction=nonstopmode -halt-on-error omnific_lengths.tex
    pdflatex -interaction=nonstopmode -halt-on-error omnific_lengths.tex
    pdflatex -interaction=nonstopmode -halt-on-error omnific_lengths.tex

No external figures or bibliography processor are needed.

For the optional calculations use Python 3 with SymPy (tested with 1.14.0).

    python check_lengths.py

The included check_output.txt records the expected results. These are
finite consistency checks. The arguments for arbitrary dimensions, powers
and series are in the manuscript.

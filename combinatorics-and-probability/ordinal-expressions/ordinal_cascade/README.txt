A GOLDEN-RATIO CASCADE FOR ORDINAL POWERS
Shortest expressions, random trees and the transition at entropy order one
Research manuscript, 12 December 2026

Reading
-------
ordinal_cascade.pdf is the complete paper. Start with Section 1 for the
main results. Sections 2 through 6 give the normalization and joint limit.
Sections 7 through 9 determine the tails and the mean. Sections 10 through
14 treat entropy, moving orders, moderate deviations and conditional shape.
Section 15 justifies the reproducible calculations.

The paper develops the ordinal powers questions left in Section 10.3
of the companion manuscript How often do ordinal expressions agree?
It recovers the necessary combinatorics directly. The fixed-order result
for q above one from that paper is quoted for comparison in Section 12.

Building the paper
------------------
The LaTeX source is self-contained. It includes the figures and bibliography.
With a standard TeX Live installation providing the packages listed in the
preamble, run the following command three times from this directory.

    pdflatex -interaction=nonstopmode -halt-on-error ordinal_cascade.tex

Reproducing the calculations
----------------------------
Use Python 3.10 or later with assertions enabled. No third-party packages
or network access are required. Keep the scripts together. Run in order.

    python3 certify.py
    python3 pressure.py
    python3 constants.py
    python3 check_trees.py

Their combined reference output is in checks.txt. The sign tests use
integer endpoints. Decimal formatting in certify.py only displays results.
The other numerical enclosures are printed in units of one millionth.
check_trees.py compares all 82,500 inputs through size 12 against the
formal recursions, including cumulative counts and geometric factors.
The optional command below regenerates the three coordinate lists
already embedded in the LaTeX source, in their original order.

    python3 curves.py

The interval programs are numerical certificates for the inequalities
in Section 15. The exhaustive tests check finite combinatorial formulas.
The asymptotic theorems are proved mathematically in the paper. This is
a research manuscript and has not been independently peer reviewed.

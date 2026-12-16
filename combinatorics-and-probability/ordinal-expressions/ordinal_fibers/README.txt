How often do ordinal expressions agree?
Permuted sums, parenthesized powers and the golden ratio

The manuscript is ordinal_fibers.pdf. All figures, references and proof
details are included in ordinal_fibers.tex.

To rebuild with a standard recent TeX Live installation, run

    pdflatex -halt-on-error ordinal_fibers.tex
    pdflatex -halt-on-error ordinal_fibers.tex

Run a third time if LaTeX requests it. No external images, bibliography
processor, special fonts or shell escape are required.

To reproduce the finite checks with Python 3.10 or newer, run

    python3 check.py

No third-party modules are needed. Leave assertions enabled. The file
check.txt contains a reference run. Floating-point displays can differ
in the last digit across Python platforms. The finite bound in Theorem 3.1,
the generating-function coefficients, the collision fractions and the
interval enclosures in Section 10.2 are checked using integer or rational
arithmetic. The sum entropy comparisons for small examples use a numerical
tolerance. The large-n mode rows use polynomial recurrences. Direct binary
bracketing enumeration stops at 12. These checks do not replace the
asymptotic arguments in the paper.

The term length counts occurrences of the base. A path of height h has
length h+1. In the code, a normal tree is a tuple of its children in
decreasing lexicographic order, with the empty tuple for a leaf.

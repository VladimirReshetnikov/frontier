THE SQUARE VANDERMONDE PERMANENT IS VNP-COMPLETE
Research manuscript, 14 December 2026

Read vandermonde.pdf. The matching identity and finite reduction are
in Sections 2-4. Section 5 proves the counting theorem. Sections 6-9
extend the construction. Section 10 explains the checks and limits.

Build the paper from the self-contained LaTeX source with a standard
TeX Live installation including LaTeX Extra and Latin Modern.

    pdflatex -halt-on-error vandermonde.tex
    pdflatex -halt-on-error vandermonde.tex

A third pass is harmless. No separate bibliography, network connection
or image assets are required.

Run the finite checks with Python 3.8 or later, without optimization.
No third-party packages are used.

    python3 check_identity.py
    python3 check_padding.py
    python3 check_windows.py

The checks cover the small matching identities, the modular padding
congruence and an example of simultaneous quadratic exponents and
multiplicities. They are independent of the external circuit lower bounds.
The manuscript is a mathematical proof proposal, with no formal
verification or claim of independent peer review.

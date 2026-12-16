# Extending near-isometries of the surcomplex and Euclidean planes

The PDF and LaTeX source contain the same manuscript. The diagrams and bibliography are included in the source. Section 1 lists the principal statements. Sections 2–6 treat the surcomplex plane. Sections 7–10 give the Euclidean results independently. Section 11 describes the checks and further questions.

## Build

With a standard TeX Live installation including TikZ, Latin Modern, titlesec and the AMS packages, run

    latexmk -pdf -interaction=nonstopmode -halt-on-error surcomplex_extensions.tex

Alternatively run pdflatex until cross-references settle. No shell escape or separate bibliography program is required.

## Finite checks

Run the following with Python 3.11 or newer.

    python3 check_examples.py

The script uses the standard library. It checks the signed slope test on subsets of the two-triangle example and on the three-point flip. It neither solves the continuous optimization problem numerically nor verifies the proofs. The manuscript is a research draft.

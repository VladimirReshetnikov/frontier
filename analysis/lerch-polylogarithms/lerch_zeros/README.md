# Exceptional zeros of the Lerch transcendent

The paper is self-contained apart from the cited classical results and the finite polynomial check in Section 3. It follows the notation of Volume III of *Polylogarithms and their Arithmetic Bridges* where possible.

## Contents

- lerch_zeros.pdf is the typeset paper.
- lerch_zeros.tex is the complete source, with the phase plot embedded as TikZ coordinates.
- census.py proves the exact finite assertions of Section 3 using integer polynomials and rational interval arithmetic. The two columns of approximate real parameters are only for orientation.
- exact.txt records a successful run through order 36.
- checks.py performs numerical cross-checks of the special values and asymptotic formulas with 75 decimal digits of working precision. It uses mpmath for direct evaluations of the Lerch function and positive-order polylogarithms. In the comparison of boundary phases the script retains the two dominant frequencies, as described in Section 10.
- diagnostics.txt records a successful run. Printed digits are numerical diagnostics, without rigorous error enclosures.

## Reproduction

Run the commands from the extracted directory. No network access is needed once the packages have been installed.

    latexmk -pdf -interaction=nonstopmode -halt-on-error lerch_zeros.tex
    python3 census.py
    python3 checks.py

A standard TeX Live installation with pdfLaTeX, Latin Modern, AMS packages, mathtools, microtype, titlesec, enumitem, fancyhdr, geometry, booktabs, TikZ, xcolor and hyperref suffices. Running pdfLaTeX repeatedly until references settle also works. The checks were run with Python 3.12, SymPy 1.14.0 and mpmath 1.3.0. Leave Python assertions enabled. The largest subresultants may take several minutes.

## Scope

No changes to the source repository are needed. The proof of the exclusion theorem, the asymptotic counting results and the integral identities are independent of the finite census. The PDF describes outstanding questions and the distinction between logarithmic and natural density.

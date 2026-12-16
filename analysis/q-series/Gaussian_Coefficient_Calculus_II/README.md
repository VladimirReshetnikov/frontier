# Gaussian Coefficient Calculus, Volume II

*Local limits, Toeplitz minors and cyclotomic transitions*  
Research manuscript, 14 December 2026

The PDF and the self-contained LaTeX source correspond to one another. Volume I is referenced in the bibliography. Its files are not needed for the build.

## Reading paths

- Section 1.5 gives the short proof of the uniform local estimate, using a Fourier estimate of Canfield, Janson and Zeilberger. Chapters 2 through 4 give the self-contained, tilted argument.
- Chapters 5 through 7 develop local inequalities, the determinant correction, the classification of exceptional distances in large rectangles and the extension to partitions in arbitrarily many colors.
- Chapters 8 and 9 can be read directly after Chapter 1. They cover the endpoint expansion, deflation of the moving zeros, and the gamma profile.
- Chapter 10 isolates the computational corollary that depends on the recent Fourier catalog. Chapter 11 distinguishes exact checks from numerical experiments and records limitations.

## Build

Use a recent TeX Live installation with pdfLaTeX, the standard AMS packages, mathpazo, Latin Modern, Helvetica, titlesec, enumitem, fancyhdr, microtype, hyperref, geometry, booktabs, mathtools and xcolor. Run this command three times in the extracted directory.

```sh
pdflatex -halt-on-error -interaction=nonstopmode Gaussian_Coefficient_Calculus_II.tex
```

No shell escape, external figures, downloaded inputs or BibTeX pass are required.

## Reproduce the calculations

Use Python 3.10 or later. The first command needs only the standard library. The second includes the exact tests and the experiments at 65 decimal digits and uses mpmath 1.3.0.

```sh
python verify.py --exact
python verify.py
```

The recorded full run appears in verification.txt. The real and complex evaluations are numerical diagnostics. The paper's universal statements rely on the mathematical arguments. The manuscript has not been peer reviewed or mechanically formalized.


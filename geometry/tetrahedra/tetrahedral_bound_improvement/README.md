# A Quantitative Improvement for Universal Tetrahedral Enclosure

Research note prepared for Vladimir Reshetnikov, 10 December 2026.

## Main result

For every compact convex body K in three-dimensional Euclidean space with nonempty interior, the minimum volume of a tetrahedron containing K is strictly less than 8.99992 times the volume of K. Together with the sharp cube obstruction, this gives the universal interval

    4.5 <= v_* <= 112499/12500 = 8.99992.

The upper endpoint decreases by 0.00008 from the bound 9 in the supplied reports. The conjecture v_* = 4.5 remains open. The note gives a self-contained derivation; it does not claim exhaustive bibliographic priority.

## Contents

- tetrahedral_bound_improvement.tex — complete LaTeX source, including bibliography and appendices.
- tetrahedral_bound_improvement.pdf — compiled paper.
- verify.py — exact rational arithmetic certificate; Python standard library only.
- verification.txt — recorded output of the certificate.
- figures/central_hulls.pdf — vector figure used by the paper.
- figures/central_hulls.png — raster version of the same figure.
- make_figures.py — reproducible scientific plotting script.
- SOURCES.md — source-access record and identification of the supplied reports.
- SHA256SUMS.txt — checksums of the delivered files other than the checksum list.

## Rebuild the paper

In a standard TeX Live or MiKTeX installation, run:

    latexmk -pdf tetrahedral_bound_improvement.tex

Alternatively:

    pdflatex tetrahedral_bound_improvement.tex
    pdflatex tetrahedral_bound_improvement.tex

The vector figure is included, so no Python packages are needed to rebuild the paper. The source uses standard LaTeX packages including amsmath, amsthm, graphicx, microtype, fancyhdr, hyperref, and cleveref.

## Check the arithmetic

Run:

    python3 verify.py

Every inequality used for the numerical certificate is evaluated with fractions.Fraction. Decimal output is for presentation only. The checker verifies the facet-stability regime, the error estimate, the inscribed-box volume bound, the final strict contradiction, and the exact upper endpoint.

The script checks finite arithmetic. It is not a formal verification of the geometric proof and does not use numerical optimization to establish the theorem.

## Regenerate the figure

With NumPy, SciPy, and Matplotlib installed:

    python3 make_figures.py

The figure shows two explicitly defined convex hulls. Its volumes are given by the proved formula in the paper; plotting is not part of the proof.

## Relationship to the attachments

Both supplied reports correctly establish the classical interval and the sharp cube obstruction. The prism formula in the first report also survives review and is reproduced in an appendix. The improvement uses an additional quantitative argument: approximate facet centroids of a second enclosure, the volume of a reflected tetrahedral hull, and an inscribed-parallelepiped estimate.

This archive contains the new paper and its companion artifacts. It does not duplicate the supplied archives or third-party papers.

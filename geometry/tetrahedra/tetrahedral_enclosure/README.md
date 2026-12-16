# The Universal Tetrahedral Enclosure Problem

Prepared for Vladimir Reshetnikov, 10 December 2026.

## Result

The exact universal constant remains an open problem in the research
literature reviewed for the paper. The conjectured value is 9/2.
The paper proves the verified interval 9/2 <= v_* <= 9, including the
sharp parallelepiped result and the general mixed-volume upper bound.
It does not claim a proof of the universal 9/2 conjecture, and it does
not claim that 9 is the best published bound after an exhaustive search.

## Contents

- tetrahedral_enclosure.tex: complete LaTeX source, with bibliography.
- tetrahedral_enclosure.pdf: compiled paper.
- figures/cube_enclosures.pdf: original vector illustration used by LaTeX.
- figures/cube_enclosures.png: convenient raster copy of that illustration.
- make_figure.py: optional figure regeneration (NumPy and Matplotlib).
- verify.py: exact finite checks using the Python standard library.
- verification.txt: recorded verification output.
- sources.md: primary sources and the statements used.

## Build

From this directory, with a normal TeX Live installation:

    pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_enclosure.tex
    pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_enclosure.tex

Alternatively:

    latexmk -pdf -interaction=nonstopmode -halt-on-error tetrahedral_enclosure.tex

The supplied vector figure means Python is not needed to build the PDF.

## Exact checks

    python3 verify.py

The script enumerates all 1728 reduced-root determinant triples and
checks explicit tetrahedra with rational arithmetic. It is not a
numerical attempt to decide the universal enclosure conjecture.

To regenerate the optional figure:

    python3 make_figure.py

The paper is an expository research report. Its mathematical arguments
are proofs of established results or elementary deductions; no novelty
or resolution of the open problem is claimed.

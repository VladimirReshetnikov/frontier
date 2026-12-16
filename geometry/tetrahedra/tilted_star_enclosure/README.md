# Directional support inequalities and tilted star tetrahedra

Research note, 10 December 2026.

## Main theorem

For every compact convex body K in three dimensions with nonempty interior,
its minimum-volume enclosing tetrahedron has volume strictly smaller than
(270000/30691) times the volume of K. Thus the universal constant satisfies

    9/2 <= v_* <= 270000/30691 = 8.797367306376461...

The previous attached bounds are 112499/12500 = 8.99992 and
90000/10097 = 8.9135386748539.... The improvement over the latter is
0.116171368477..., reducing the width of its interval by 2.632159%.
The conjecture v_* = 9/2 remains open.

The proof retains the mixed-volume normalization of the stronger report and
strengthens its two main estimates: a directional affine support minorant
from an intercept-product inequality, and a tilted family of four star
enclosures. Two rational parameter regimes cover the full range that is
excluded. A one-regime certificate gives the simpler bound 6750/767.
A separate result gives the bound 135/(12*cuberoot(81/2)-18) < 5.817
for bodies having an exactly minimal opposite parallel enclosure, including
centrally symmetric bodies. The paper also explains and uses the exact
reflected-hull identity of the weaker report in a conditional estimate.

## Contents

- `tetrahedral_enclosure.tex`: complete standalone LaTeX paper.
- `tetrahedral_enclosure.pdf`: compiled 12-page PDF.
- `verify.py`: exact rational arithmetic certificate, standard library only.
- `verification.txt`: successful output with exact fractional margins.
- `SOURCES.md`: identification of input reports and literature access record.
- `SHA256SUMS.txt`: checksums of the above files and this README.

## Rebuild the PDF

Run twice using TeX Live or MiKTeX:

    pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_enclosure.tex
    pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_enclosure.tex

## Verify the numerical certificate

    python3 verify.py

All proof comparisons use `fractions.Fraction`; decimal formatting uses
`decimal.Decimal` for presentation. The verifier checks the three directional
endpoint inequalities, the tilted-star cubic comparison, the signs of the
mixed-volume coefficients, coverage by the two closed intervals, the
quadratic endpoint contradictions, the resulting improvement, and the
special-case rational comparison. The proof of the continuous geometric
implications is in the paper. This is not a Lean or other proof-assistant
formalization, nor an exhaustive bibliographic priority search.

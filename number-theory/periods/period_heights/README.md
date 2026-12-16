# Logarithms of periods and the algebraic rank of Faltings heights

Research manuscript, 12 December 2026

## Reading guide

The coefficient field B is the algebraic closure in the complex numbers of
the fraction field of all ordinary Kontsevich–Zagier periods. Section 1
defines a larger field B↑ using specified implicit exponential equations.

- Theorems 1.2 and 3.1 give logarithmic and mixed transcendence degrees.
  The proof for a finite list is in Sections 2 and 3. Appendix A treats
  arbitrary ordinary coefficients. Appendix B derives the projecting
  subgroup used in the proof from the stated comparison inputs.
- Theorem 3.3 and Corollary 3.4 allow another logarithm after exponentiation.
  Example 3.5 treats the exponential periods exp(n) − 1.
- Theorem 1.3 gives the height rank formula. Section 4 proves it and
  records both metric conventions. Corollary 4.4 gives the elliptic case.
- Sections 5 and 6 compute ranks for CM heights, relative zeta derivatives,
  logarithms of rational gamma values and odd Dirichlet derivatives.
- Corollary 7.1 combines five families into one independence statement.

## Status

These are conditional results. Section 1.3 specifies the inputs from the
December 11 preprints. Appendix B isolates the comparison estimates used.
The general abelian-variety application also uses the stated Mumford–Tate
equality. The paper distinguishes the cases that use only classical group
identifications. It makes no priority claim. It does not settle unrestricted
relative Schanuel rank or the general exponential period conjecture.

The bibliography links to fixed source revisions where available and
identifies all five earlier manuscripts supplied with the problem. All
typesetting inputs are in the TeX file. None of the cited manuscripts is
required to build the PDF.

## Files and reproduction

- `period_heights.tex` is the complete LaTeX source with inline bibliography.
- `period_heights.pdf` is the compiled paper.
- `check_ranks.py` uses only Python 3.10 or newer and its standard library.
- `checks.txt` records the expected output.
- `SHA256SUMS` covers the files above and this README.

Run the following commands from the extracted directory with a standard
TeX Live installation. No BibTeX run or shell escape is needed.

```sh
pdflatex -interaction=nonstopmode -halt-on-error period_heights.tex
pdflatex -interaction=nonstopmode -halt-on-error period_heights.tex
pdflatex -interaction=nonstopmode -halt-on-error period_heights.tex
python3 check_ranks.py
```

The checks use integer or rational arithmetic. They include a seeded
sample of determinant calculations, exhaustive CM averaging on signed
permutations through dimension five, Hurwitz ranks for selected levels,
the character calculation for three cubic twists, and cyclotomic
factorizations. They test the finite identities. A successful run does
not certify the comparison inputs or prove numerical transcendence.

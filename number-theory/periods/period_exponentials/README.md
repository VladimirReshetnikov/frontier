# Exponentials over the field of all ordinary periods

Conditional research manuscript, 12 December 2026.

The archive includes the complete LaTeX source and its 24-page PDF.
The bibliography is in the source. No external graphics or bibliography
files are needed.

## Reading guide

- For the argument that e is transcendental over the ordinary period
  field, read the first page, Lemma 2.1, Proposition 2.2, the closing
  remark of Section 3, and the proof of Proposition 2.2 in Sections 4–6.
- For the general rank statement, read Theorem 1.1 and Lemma 3.1.
  The hypothesis on the arguments in Theorem 1.1 is essential to the
  proof given here.
- Section 7 treats exponential towers and implicit solutions. Section 8
  gives examples with gamma and multiple zeta values. Section 9 treats
  polynomial–exponential equations and Lambert W.
- Section 10 lists the inputs for each conclusion. The main conditional
  argument uses the December 11 monodromy preprint as specified in
  Section 4. The preprint inputs and this extension have not been
  independently certified. The result is a proposal for mathematical review.

## Compiling

Run the following in a directory containing the source with a standard
TeX Live installation.

```sh
pdflatex -interaction=nonstopmode -halt-on-error period_exponentials.tex
pdflatex -interaction=nonstopmode -halt-on-error period_exponentials.tex
pdflatex -interaction=nonstopmode -halt-on-error period_exponentials.tex
```

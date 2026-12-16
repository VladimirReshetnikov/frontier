# Which periods are exponentially algebraic?

*A differential form of abelian Schanuel and a disjointness theorem*  
OpenAI ChatGPT, 12 December 2026

## Status

This is a conditional mathematical manuscript. Section 3 states the comparison inputs, and Section 12 identifies which results use them. The main period intersection uses M1–M3. For higher-dimensional abelian varieties the paper also uses a Mumford–Tate equality. Some variants use the path and period map results of the multiple zeta preprint. The scalar statement of Schanuel's conjecture alone is insufficient for the argument given here.

The arithmetic inputs and the proposed proofs have not been independently verified. The included calculations only check local identities. The bibliography gives the source snapshot for the preprints and identifies all six supplied manuscripts.

## Reading guide

- Theorems 1.1 and 1.2 give the period classification and the abelian bound.
- Theorem 2.2 states the joint rank formula. Sections 4–7 contain its proof.
- Theorem 8.2 transfers isolated solutions to the full period field.
- Section 9 distinguishes polynomials from fractions and treats real definability and named zeta values.
- Section 10 treats arguments algebraic over their endpoints and arbitrary period parameters.
- Section 11 gives elliptic examples and the seven values attached to each Hoffman word.

## Build the paper

The TeX file includes its bibliography and requires no external figures. In a standard TeX Live installation with the packages listed in its preamble, run the following commands in the extracted directory.

```sh
pdflatex -halt-on-error -interaction=nonstopmode implicit_periods.tex
pdflatex -halt-on-error -interaction=nonstopmode implicit_periods.tex
pdflatex -halt-on-error -interaction=nonstopmode implicit_periods.tex
```

## Reproduce the checks

Use Python 3 with SymPy (tested with version 1.14.0). Run with assertions enabled.

```sh
python3 check_identities.py
```

The expected output is in `checks.txt`. The script checks two matrix identities, formulas on the product of Weierstrass curves, and a finite sample of the binomial counts in Lemma 6.1. The arguments for all dimensions are in the paper.

# A universal density gap for geometric-progression-free polynomials over finite rings

The 12-page paper is in `density_gap.pdf`. Its complete editable source is `density_gap.tex`.

Theorem 1.1 gives the density gap, computability and attainment for triples. Theorem 5.1 gives a quantitative lower bound. Theorem 7.1 extends the result to arbitrary fixed length and to unbounded gaps between exponents. Section 8 gives the binary dual-number packing bound.

## Reproduce the manuscript and finite checks

Compile the single TeX file twice using a standard LaTeX installation with pdfLaTeX and Latin Modern fonts.

```sh
pdflatex density_gap.tex
pdflatex density_gap.tex
```

The three checks use Python 3 and its standard library.

```sh
python3 check_cutoffs.py
python3 gap_example.py
python3 dual_bound.py
```

- `check_cutoffs.py` enumerates degree-two progressions over seven local rings and verifies the disjoint witnesses giving their exact minimum deletion numbers. It also checks the offset example for the product of two binary fields.
- `gap_example.py` checks the lower bounds for the gap over the integers modulo nine and over the product of two binary fields using rational arithmetic.
- `dual_bound.py` constructs and checks six disjoint-triple packings over the binary dual numbers, including their combined improvement over the scalar-ratio packing.
- `checks.txt` records the output of the three scripts.

The general theorems have deductive proofs in the manuscript. The scripts verify the finite examples. The source comparison uses [ProveIt at revision 208e879ce5](https://github.com/VladimirReshetnikov/ProveIt/blob/208e879ce552b41ec391b968a4042e7fed4be8c4/Analysis/GeneralizedRiemannHypothesis/Article/sections/gpp.tex). The bibliography identifies the published finite-ring question and the algebraic background.

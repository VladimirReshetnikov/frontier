# When the base and the argument approach one together

Boundary expansions, cancellation and the motion of zeros of basic hypergeometric series
(14 December 2026, 25 pages)

## Starting point

This article continues Part II, Chapters 8–13, of Vladimir Reshetnikov's
[q-Series and Inverse q-Analogs](https://github.com/VladimirReshetnikov/ProveIt/tree/main/Analysis/FabiusFunction/docs/semi-formalized-research-frontiers/drafts/exponents-and-q-series/q_pochhammer_q_binomial_monograph).
The direct starting point is the Chapter 9 theorem with TeX label
`thm:classical-hypergeometric-limit`. The paper studies nonterminating
series. For the usual unilateral convention set the last denominator
exponent equal to one.

The Git blob identifiers of the source files consulted for this part are

- `q_pochhammer_q_binomial_monograph.tex` — `f7cfbdc31b01c3dcab76c3647235e2075b04ddca`
- `chapters/09_very_well_poised_summations.tex` — `3b69a3bb40cf86f27894d3e91e61cf7c0af3313d` (printed Chapter 10)

## Reading guide

- Sections 1–5 derive the two asymptotic series and their factorial error bounds.
- Sections 6–9 treat logarithms, bilateral cancellation, reduction of moments and the inverse problem.
- Sections 10–13 locate the interlacing zeros near one, along the cut and at infinity.
- Section 14 gives sharp uniform estimates on the closed unit disk after removing the pole.
- Section 15 explains the numerical checks and lists open problems.

## Building the paper

The source contains the bibliography and all coordinates for the TikZ figure.
No external image or data files are required. A full TeX Live installation
with pdfLaTeX, Latin Modern, AMS, TikZ, microtype, mathtools, bookmark,
xurl, fancyhdr, booktabs, geometry and enumitem suffices. Run twice.

```sh
pdflatex -halt-on-error -interaction=nonstopmode boundary_limits.tex
pdflatex -halt-on-error -interaction=nonstopmode boundary_limits.tex
```

## Reproducing the checks

Use Python 3.10 or newer with assertions enabled. The first script uses
SymPy and mpmath (tested with versions 1.14.0 and 1.3.0). The second
uses the Python standard library.

```sh
python verify.py
python zeros.py
python zeros.py --points
```

The first two outputs are included as `checks.txt` and `zero_checks.txt`.
The third command prints the plot coordinates embedded in the TeX file.

The rational tests compare the two constructions of the correction
polynomials through order eight, test reflection, and recover the reduced
parameter lists for three examples from a single observation direction
x = 11/13. They also check the delayed logarithm and the displayed
bilateral coefficients. The table in the article uses 1/t for the first
column and multiplies the bilateral residual by 10^9. The program prints
t and the unscaled residual. All direct sums and bisections are
floating-point illustrations. The proofs do not depend on them.

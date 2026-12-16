# Sharp gaps near every even resonance

[Topic](../README.md) · [PDF](even_resonances.pdf) · [TeX](even_resonances.tex)

This note proves
the right-hand local gap law at every even step ratio 2m and for every
fixed number of positive frequencies. It includes a sparse sine
positivity lemma, the exact local contact branch, the first two
nonzero corrections, uniqueness of the positive annihilator, and an
extension to non-arithmetic perturbations. The proof uses no computation.

- even_resonances.tex / .pdf: full proof and references.
- check_constants.py: rational checks for 252 (m,K) pairs, including
  the cubic formula for two different perturbation directions.
  Uses standard Python only.
- numeric_examples.py: illustrative high-precision solutions of the
  contact equations; requires mpmath.
- checks.txt: output of both scripts.

For the special case m = 1, the end of Section 5 gives a direct sine-power calculation and explains the exceptional cubic coefficient when K = 1. The [first-resonance checks](first_check_constants.py) cover K = 1 through 40. See also the [contact examples](first_numeric_examples.py) and [their output](first_checks.txt).

Compile the PDF with pdflatex twice. The neighborhoods are qualitative.
The result does not assume RH or GRH.

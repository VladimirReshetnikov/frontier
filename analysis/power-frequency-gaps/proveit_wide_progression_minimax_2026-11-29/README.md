# Wide zero-free progressions: minimax and exact contacts

- progression_phase.tex and progression_phase.pdf: the five-page proof.
- check_contacts.py and contact_checks.txt: 55-digit continuation checks
  at 36 finite ratios for K=1,2,3, initialized by discretized minimax.
  These numerical diagnostics are not interval certificates.
- check_constants.py and constant_checks.txt: exact rational checks of
  the cusp coefficients against the earlier fixed-resonance formula.

Rebuild with two runs of pdflatex progression_phase.tex.
For the checks, install mpmath, numpy, scipy, and sympy in your usual
Python environment, then run both .py files with Python 3.

The theorem applies to every fixed K and all sufficiently large b/N.
The large-r threshold is not quantified. The result is unconditional,
does not make a priority claim, and does not cover all smaller ratios.
This is separate from the two-frequency empirical-width law; it uses
the same article's progression problem, not the statistics of L-function zeros.

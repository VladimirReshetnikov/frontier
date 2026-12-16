# Synchronized prime races and the conductor cusp

Research note for ProveIt, 28 November 2026.

## Contents

- `paper.pdf`: compiled mathematical paper.
- `paper.tex`: complete LaTeX source (ordinary TeX Live packages).
- `check_conductors.py`: exact finite Fourier and CRT checks, using SymPy's cyclotomic polynomial arithmetic.
- `checks.txt`: output of the verification run (1,775 exact identities over 25 moduli).
- `SOURCE_MAP.md`: inspected repository declarations, blob IDs, and dependency boundary.
- `FORMALIZATION.md`: proposed Lean integration outline, explicitly not mechanically checked.
- `SHA256SUMS`: integrity manifest for the deliverables.

## Reproduce

```
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
python -m pip install sympy  # if necessary
python check_conductors.py
sha256sum -c SHA256SUMS
```

The primary contribution is a synchronized, prime-only, positive kernel whose two-term small-shift asymptotic recovers every primitive conductor by finite Fourier inversion. Its off-identity slopes recover the CRT product graph and exact depth-dependent edge weights. The mathematical proof is conditional on the stated GRH premise, which is the conclusion of the supplied repository; neither the existing Lean proof nor this new result was replayed in Lean during this session. Literature priority for the specific formulation is not certified. No repository changes were made.

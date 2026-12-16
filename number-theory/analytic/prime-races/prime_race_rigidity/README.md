# Record Prime Excess Forces Global Recurrence

Research note, 28 November 2026. A mathematical consequence of the Dirichlet GRH using the same smoothed prime observable and transform as the linked Lean development. The proof does not assume simplicity or rational independence of zero ordinates.

## Contents

- `paper.pdf`: compiled research note, complete analytic proof and references.
- `paper.tex`: self-contained LaTeX source (no external figures or bibliography database).
- `check.py`: reproducible numerical demonstrations of the exact correction and positive-definite/rigidity inequalities using prime-power sums for q=1,4, plus a synthetic example with repeated and dependent frequencies.
- `numerical_checks.txt`: output of the completed numerical run.
- `source_notes.md`: repository provenance, mathematical dependencies, and formalization plan.
- `requirements.txt`: dependencies of the numerical demonstration.

## Reproduce

```
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
python -m pip install -r requirements.txt
python check.py
```

The article proves the exact corrected formula, sharp scalar envelope, quantitative simultaneous dilation and residue-shift rigidity for all divisors, strictness and a genuine prime-discrepancy metric, relatively dense near-record times with a positive lower density, a single sequence of recurrent dilations for every fixed modulus, and a transfer to the specific quadratic-twist observables in ProveIt.

## Scope

A human-readable proof from the Dirichlet GRH and standard analytic number theory. Upstream RH/GRH formal verification is independently documented; the modified ProveIt checkout was inspected but not rebuilt, and the new results were not formalized or checked in Lean. The numerical tests are floating-point illustrations, not certified arithmetic or a mathematical proof. The combination of results is proposed as a research contribution; no claim of established literature priority is made. The linked repository was not changed.

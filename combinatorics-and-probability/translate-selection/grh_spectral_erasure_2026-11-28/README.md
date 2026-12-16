# A sharp spectral erasure law for translated subspaces

Research note for ProveIt, 2026-11-28.

## Contents

- `spectral_erasure.tex`: self-contained LaTeX source, with references.
- `spectral_erasure.pdf`: compiled 10-page research note.
- `verify.py`: exact rational coordinate-family checks, floating-point small-bias checks, and Fourier-frequency examples.
- `checks.json`: reproducible output of `verify.py` (6,684 exact retained-family cases and 1,920 numerical nonuniform examples).
- `SOURCE_MAP.md`: inspected source files, Git blob IDs, and the correspondence with the note.

## Rebuild and test

```sh
pdflatex -interaction=nonstopmode -halt-on-error spectral_erasure.tex
pdflatex -interaction=nonstopmode -halt-on-error spectral_erasure.tex
python3 -m pip install numpy  # if NumPy is not already installed
python3 verify.py > checks.json
```

The algebraic main results are unconditional. The prime-height application uses Dirichlet GRH and the standard smooth explicit formula. The Lean development was inspected through GitHub but not independently rebuilt or replayed; the new results are written proofs, not Lean-checked declarations. The source's own second-moment estimate does not establish a positive gap of the normalized overlap graph. A separate analysis is needed before using the gap-dependent part inside the arithmetic proof. The uniform-density and frame-erasure literature is relevant; a targeted search is not sufficient to establish priority for the candidate new statements.

The exact checks are finite tests of the stated examples, and the floating-point checks are diagnostics, not proofs. The paper contains the proofs and limitations.

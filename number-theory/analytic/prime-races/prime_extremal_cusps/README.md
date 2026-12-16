# Extremal prime-remainder cusps

Research note for the supplied ProveIt Dirichlet-GRH project, 28 November 2026.

## Contents

- `extremal_cusps.pdf`: compiled, human-readable theorem and full mathematical proof relative to Dirichlet GRH and standard analytic prerequisites.
- `extremal_cusps.tex`: complete self-contained LaTeX source; bibliography inline.
- `check_conductors.py`: exact finite check of the conductor Fourier identity by explicit enumeration of characters and integer polynomial reduction at roots of unity.
- `verification.txt`: actual output of the checker for q=1,...,150.
- `SOURCES.md`: inspected GitHub paths, exact blob hashes, literature and scope.
- `LEAN_PLAN.md`: proposed dependency architecture and precise formalization obligations; not a compiled Lean proof.
- `SHA256SUMS`: integrity manifest.

## Reproduce

```
pdflatex -interaction=nonstopmode -halt-on-error extremal_cusps.tex
pdflatex -interaction=nonstopmode -halt-on-error extremal_cusps.tex
python -m pip install sympy
python check_conductors.py --max-q 150
sha256sum -c SHA256SUMS
```

The theorem identifies the limiting profiles of all reduced-residue prime remainders at near-maximal returns of the identity class, including exact cusp slopes and a universal twisted slope of log(d)/2. It uses the ramp kernel and residue transform from the supplied proof, plus classical zero-counting and Fourier analysis. Neither simple zeros nor linear independence of zero ordinates are assumed.

## Verification and limitations

The supplied repository reports GRH and upstream independent proof checks; the task did not replay that proof. The new paper establishes GRH implies the stated theorem. It has not been formalized or kernel-checked in Lean. The finite checker tests only the conductor calculation, not GRH or the analytic part. Literature searches were targeted, not exhaustive; the result is a proposed new application rather than a verified priority claim. Existing binary ZIP files in the repository's incoming directory were not compared. No repository files were changed.

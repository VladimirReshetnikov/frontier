# Isolated extremality for complete Euler factors

Research note, 29 November 2026.

## Contents

- `paper.pdf`: compiled research manuscript.
- `paper.tex`: complete LaTeX source, including bibliography.
- `verify.py`: independent, standard-library-only Python regression checks using exact integer and rational arithmetic (not numerical root matching).
- `verification.json`: recorded output of the checks.
- `PROVENANCE.md`: source links, assumptions, and scope of the new argument.
- `SHA256SUMS`: SHA-256 checksums for the above files.

## Reproduce

Run `pdflatex -interaction=nonstopmode -halt-on-error paper.tex` twice. Run `python3 verify.py > verification-rebuilt.json` and compare with `verification.json`.

## Status

The compact-group result and the asymptotic Artin and abelian consequences use standard unconditional theorems. The finite-window recognition theorem uses the stated Dirichlet GRH estimate in the repository. The manuscript gives human-readable mathematical proofs; it is not a Lean formalization, and this session did not independently build the upstream Lean development. The numerical/exhaustive tests supplement the proofs but do not replace them. The nondyadic gap is explicit but is not claimed optimal; the exact general nondyadic infima remain open in this note. Literature priority is not certified.

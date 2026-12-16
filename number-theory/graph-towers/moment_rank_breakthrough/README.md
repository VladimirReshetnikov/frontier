# The sharp rank barrier for vanishing moments

Research packet dated 2026-11-29, for `Analysis/GeneralizedRiemannHypothesis` in ProveIt.

## Contents

- `report.tex`, `report.pdf`: complete human-readable proof (9 pages).
- `check.py`: standard-library Python, exact integer and finite-field tests.
- `checks.json`, `checks.txt`: machine-readable and human-readable output of the executed checks.
- `PROVENANCE.md`: source path, blob, dependency and novelty notes.
- `SHA256SUMS`: checksums of all six files above plus this README.

## Result

For spanning vectors over characteristic zero or characteristic greater than `2m`, the first nonzero even moment `t` satisfies `d*t <= a <= m`, where `a` counts distinct nonzero steps up to sign. The manuscript proves the sharp universal bound, a quotient refinement, disjoint basis packing, an equality-case matrix polynomial, exact finite-field maxima for `m < 3d`, and sharp leading coefficients in the spanning-tree problem. The proof also works for moments of degrees `q,2q,...`, under characteristic greater than `q*m`.

## Reproduce

```
python3 check.py
latexmk -pdf -interaction=nonstopmode -halt-on-error report.tex
sha256sum -c SHA256SUMS
```

Run checksum verification on the original distributed files before rebuilding (PDF bytes can depend on the TeX environment and build time). All exact tests in `checks.txt` passed. No third-party Python packages are required. The compiled PDF was rendered and visually inspected. No Lean formalization is claimed. The new main theorems are unconditional; only the optional effective prime-counting statement assumes Dirichlet GRH. The exact maximum at every prime outside the stated regimes and global priority remain unestablished.

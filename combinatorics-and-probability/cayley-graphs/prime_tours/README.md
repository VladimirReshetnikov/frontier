# Universal fault-tolerant prime tours

Research note, 28 November 2026. The main theorem assumes Dirichlet GRH in the form given in the supplied ProveIt Lean source. It also uses the graph theorems in arXiv:2507.22807 (Theorems 1.5, 1.8) and arXiv:2609.26655 (Theorem 1.10). Their statements were consulted; their proofs were not independently replayed. The paper proves an arithmetic transfer and balanced-label counting consequence. Novelty is a candidate assessment, not a certified priority claim. No new Lean proof was compiled.

## Files

- `prime_tours.tex` — standalone LaTeX manuscript, with bibliography.
- `prime_tours.pdf` — compiled manuscript.
- `verify_examples.py` — finite checks of unit-group spectra, the quadratic-character cut formula and Hamilton cycles.
- `cycle_certificate.json` — explicit 52-vertex tour after deletion of prime label 7 modulo 53, with distinct adjacent labels.
- `verification.json` — output of the verification script.
- `sources.md` — source declarations, consulted paths, blob identifiers and literature notes.
- `SHA256SUMS` — checksums for all preceding files.

## Reproduce

In a TeX Live environment:

```sh
pdflatex -interaction=nonstopmode -halt-on-error prime_tours.tex
pdflatex -interaction=nonstopmode -halt-on-error prime_tours.tex
```

For the finite arithmetic examples (Python 3.9+, NumPy, SymPy):

```sh
python -m pip install numpy sympy
python verify_examples.py
```

The output should agree with `verification.json` to displayed precision (minor differences in floating-point FFT results can occur across platforms). Cycle checks and degree/cut counts are exact. These finite computations do not establish the asymptotic theorem, and the small examples are not claimed to meet the spectral constants of the cited graph theorems. The choice of the universal prime list in the paper is existential; the script is not a general algorithm for finding it or for finding Hamilton cycles at asymptotic scales.

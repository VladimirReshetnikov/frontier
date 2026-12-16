# Sharp return-probability mixing for finite-field matrix ranks

A research note derived from the positive-type finite-group estimate in the readable Alpöge GRH proof, dated 2026-11-28.

## Contents

- `return_mixing.tex`: complete self-contained mathematical manuscript (LaTeX).
- `return_mixing.pdf`: compiled 9-page paper.
- `check_return_mixing.py`: reproducible small finite-field experiments.
- `checks.txt`: output of the actual run of the verification script.

## Reproduce

With a standard TeX Live installation:

```sh
pdflatex -interaction=nonstopmode -halt-on-error return_mixing.tex
pdflatex -interaction=nonstopmode -halt-on-error return_mixing.tex
```

With Python 3.10+ and NumPy:

```sh
python check_return_mixing.py
```

The computations use only prime fields in small dimensions; the human-readable proof covers all prime powers. The incidence checks combine numerical spectra with exact integer trace identities; containment and Gaussian inversion examples use exact rational arithmetic. The final total variation estimates are also compared numerically. These are supplemental checks, not a formal verification of the theorem.

## Status

The sharp local containment inequality and its nullity-law corollaries are unconditional. The novelty claim is limited to the combined centered return-excess bound, exact optimality and rank-law consequence; Grassmann incidence spectra and the general positive-type method are established techniques. The related ProveIt `Article/sections/cmp.tex` was inspected to distinguish its ordered-frame results. No independent literature-wide priority claim, fresh kernel replay of the RH/GRH source, or new Lean compilation is asserted. No repository changes were made.

The manuscript records relevant Git blob hashes, source links, limitations, and further research questions.

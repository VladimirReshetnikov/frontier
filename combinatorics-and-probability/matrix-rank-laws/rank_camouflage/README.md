# Exact rank camouflage on finite Grassmannians

Research packet dated 28 November 2026.

## Contents

- `rank_camouflage.tex` — self-contained LaTeX research note, with complete proofs, source links, a stability theorem, and further questions.
- `rank_camouflage.pdf` — compiled paper.
- `verify.py` — exact rational/integer computation for GL(4,2). Requires Python 3 and SymPy.
- `verification.txt` — output of the successful run.
- `sources.md` — source identifiers and scope of the comparison.

## Reproduce

```sh
pdflatex -interaction=nonstopmode -halt-on-error rank_camouflage.tex
pdflatex -interaction=nonstopmode -halt-on-error rank_camouflage.tex
python verify.py
```

The theorem is unconditional and is inspired by the positive-type stabilizer-mass argument in the GRH proof. The general proof is mathematical, not Lean-certified. The example verifies all 20,160 group elements and the resulting 35-by-35 transition matrix. This is a finite computational check, not a substitute for the proof. No claim of established publication priority is made.

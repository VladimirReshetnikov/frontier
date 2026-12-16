# Weighted Sparse Separation and Joint Digit Statistics of π

A research manuscript deriving new digit-block packing, affine-complexity, and joint multiplier-ensemble theorems from the curve-period integer subspace theorem at the requested OpenAI commit.

Contents:

- `pi_weighted_blocks.tex`: complete LaTeX source.
- `pi_weighted_blocks.pdf`: compiled paper.
- `SOURCE_AUDIT.md`: source provenance and scope of verification.
- `checks.py`: standard-library Python program certifying finite digit examples by rational interval arithmetic and checking finite inequalities.
- `checks.json`, `checks.txt`: actual output of the finite checks.
- `build.sh`: rebuilds the paper and checks.
- `SHA256SUMS`: integrity manifest.

Run `python3 checks.py` or `bash build.sh` (requires a standard TeX Live installation with latexmk). The manuscript provides proofs conditional on an imported theorem whose public Lean interface was inspected but whose transitive proof closure was not replayed. The paper does not prove normality or simple normality of π itself. It includes an unconditional counterexample showing the limitation of scalar multiplier ensembles.

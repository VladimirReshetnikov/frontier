# Three scales in a random selection of Riemann zeta zeros

Prepared for Vladimir Reshetnikov, 28 November 2026.

Start with **zeta_selection.pdf**. The complete proof is in the accompanying LaTeX source.

## Main result

Select exactly n labelled positive zeta-zero ordinates with probability proportional
to the product of their inverse squares. The source RH theorem identifies the
partition function with the normalized 2n-th Taylor coefficient of xi at 1/2.

The first omitted height and largest selected height have independent limiting
Weibull(3) and Frechet(1) laws, at scales n^(2/3)/log n and n^2/log n respectively.
The bulk has a half-Cauchy law at scale n/log n. A conditional Gaussian theorem,
an exact finite-n infinite-mean phenomenon, and a general spectral version are proved.

The new limit theorems are human-readable proofs, not Lean-verified theorems.
The standard conditional Bernoulli and determinant identities are credited to prior
work. The specific joint opposite-edge result was not located in the checked sources;
this is not an exhaustive historical-priority claim.

## Source pin

Repository: https://github.com/VladimirReshetnikov/ProveIt

Commit: fc45ff3bda61ac55a2d6a098ad09df4d4d4d3d46

See verification/source_manifest.json for exact paths and hashes, and
verification/review.md for verification scope.

## Rebuild

Run `bash build.sh` with a standard TeX Live installation, Python 3, NumPy and Matplotlib.
Numerical checks additionally use mpmath. The supplied PDF was compiled from this
LaTeX source and visually inspected.

From the extracted archive's root, reproduce the numerical tables offline with:

```sh
python3 code/check_ensemble.py --zeros data/numerical/zeros_approx.txt --output-dir rerun
python3 code/check_ensemble_extended.py --zeros data/numerical_extended/zeros_approx.txt --output-dir rerun_extended
```

The extended program checks n = 16, 32, 64, 128. The original program supplies
independent positive-coefficient calculations at smaller sizes. The extended
contour implementation is preferred for bulk expectations. Each data directory
documents its methods, input precision, and coverage limits.

The numerical program and its data are illustrative high-precision calculations.
They are not interval-certified or substitutes for the analytic proofs.
The mathematical model has an infinite population; probabilities using a finite
upper cutoff retain the full xi-coefficient normalizer.

## Contents

- zeta_selection.tex / zeta_selection.pdf: complete paper.
- code/: numerical identity checks and figure generation.
- data/: numerical outputs and attributed approximate zero ordinates.
- figures/: exact limiting-law plots.
- verification/: source provenance and proof-check record.
- formalization_plan.md: an explicit route to a future Lean development.

No remote repository was modified by preparing this package.

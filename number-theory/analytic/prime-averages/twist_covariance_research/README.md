# Conductor-uniform covariance floor for quadratic-twist prime errors

Research note, 28 November 2026.

## Contents

- `twist_covariance.tex` — self-contained LaTeX manuscript, including proof, references, novelty and limitations.
- `twist_covariance.pdf` — compiled manuscript.
- `check_kernel.py`, `checks.txt` — independent numerical checks of the rational Fourier kernel, the sinc-square notch, the increment constants, positive definiteness of a sample kernel matrix, and the exact finite signed-divisor inequality. No numerical Dirichlet zeros are used; these checks are not formal verification of the analytic proof.
- `source_map.tsv` — Lean and guide source anchors and retrieved blob identities.
- `formalization.md` — proposed Lean decomposition and unverified obligations.

Rebuild with `pdflatex -interaction=nonstopmode -halt-on-error twist_covariance.tex` twice. Run the optional checks with `python check_kernel.py` (NumPy and SciPy).

## Status

The theorem is a classical derivation using Dirichlet GRH, the exact signed residue formula in ProveIt, and standard explicit-formula machinery. Independent verification of the upstream GRH result is documented by Michael Rubinstein and Andrew Sutherland; neither this ProveIt checkout nor the new theorem has been kernel-replayed here. No claim of publication priority, matching upper bound, resolution of a named open conjecture, or uniform convergence rate in the logarithmic averaging variable is made. The main contribution is the uniform lower bound (including unrestricted q/d growth) with central-zero removal by a nonnegative spectral notch and the arbitrary-small-increment strengthening.

# Exact Asymptotic Complexity Laws for Matrix Decompositions and Moore–Penrose Pseudoinversion

[Topic](../README.md) · [Paper](matrix_decompositions_pseudoinverse.pdf) · [LaTeX source](matrix_decompositions_pseudoinverse.tex) · [Overview](../../../complexity-overview.pdf)

For a square input the exponent saving peaks at rank exponent $1/\sqrt3$ and equals $1-\sqrt3/2$. The upper exponents have arbitrarily small fixed slack.


Companion code and verification suite for the paper:

> **Exact Asymptotic Complexity Laws for Rank-Profile Matrix Decompositions, Rectangular QR and Complete Orthogonal Factorization, Moore–Penrose Pseudoinversion, and Polynomial Hermite Normal Forms**

## Directory Layout

- `matrix_decompositions_pseudoinverse.tex` — Self-contained LaTeX manuscript (compatible with both `lualatex` and `pdflatex`).
- `matrix_decompositions_pseudoinverse.pdf` — Compiled PDF manuscript.
- `src/rank_profile_pluq.py` — Exact `OpenAI 379` rectangular exponent $\omega(a,b,c)$, factored quadtree derivative $\phi'(\theta) < 0$, and deterministic rank-adaptive quadtree Rank-Profile Matrix $\mathcal{R}_A$, compact `PLUQ`, `RREF`, canonical nullspace basis, and reflexive $\{1,2\}$-generalized inverse.
- `src/rectangular_qr_urv.py` — Recursive column-halving Compact-WY Householder `QR` ($|T_{i,j}| \le 2$, $\|T\|_F < \sqrt{2}\,r$, fixed-precision normwise backward stability) and Double-Rectangular-WY Complete Orthogonal Decomposition (`URV`) with unsquared condition number $\kappa_2(\widehat{T}) = \kappa_2(A)$.
- `src/moore_penrose_exact.py` — Exact rational integer-skeleton double-Gram Moore–Penrose pseudoinversion, exact symbolic dual-ring $\mathbb{Q}[s,t]/(s^2,t^2)$ lower-bound jet verifier for $A_\eta(s U, t V)^+$, and finite-field $\mathbb{F}_p$ isotropic existence dichotomy.
- `src/integer_bit_and_poly_hnf.py` — Cauchy–Binet Volume-Squared integer clearing law $\operatorname{Vol}_r(A)^2 A^+ \in \mathbb{Z}^{n \times m}$, smaller-side balanced radix digit-sliced integer pseudoinversion, and degree-sliced rectangular polynomial Hermite Normal Form over $\mathbb{F}_p[x]$.
- `tests/run_all_verifications.py` — Master verification script auditing all four main theorems and generating `results/verification_report.json`.
- `results/verification_report.json` — Recorded computational verification metrics.

## Running the Verification Suite

```bash
python3 tests/run_all_verifications.py
```

Requires Python 3.10+ and NumPy. Runs in ~3 seconds with zero external network access.

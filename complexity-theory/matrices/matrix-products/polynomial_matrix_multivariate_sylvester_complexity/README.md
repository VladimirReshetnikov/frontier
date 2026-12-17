# Exact Complexity Laws for Rectangular Polynomial Matrix Normal Forms, Minimal Kernel & Approximant Bases, Multivariate Power-Series Composition, and Structured Sylvester Systems

[Topic](../README.md) · [Study 363 in the overview](../../../complexity-overview.pdf#page=180) · [PDF](polynomial_matrix_multivariate_sylvester_complexity.pdf) · [TeX](polynomial_matrix_multivariate_sylvester_complexity.tex) · [Verifier](verify_polynomial_matrix_multivariate_sylvester.py)

This archive contains the complete LaTeX source, compiled 34-page PDF manuscript, and exact Python + SymPy computational verification suite for five asymptotic complexity results building upon the post-2026 algebraic complexity results in `VladimirReshetnikov/frontier/tree/main/complexity-theory`, `openai/math` (Family 379), `anthropics/formal-math`, and `VladimirReshetnikov/ProveIt/tree/main/docs/theorems/web`.

## Archive Contents
- `polynomial_matrix_multivariate_sylvester_complexity.pdf`: Compiled 34-page publication-grade research paper.
- `polynomial_matrix_multivariate_sylvester_complexity.tex`: Self-contained LaTeX manuscript (compiles cleanly with two passes of `pdflatex`).
- `verify_polynomial_matrix_multivariate_sylvester.py`: Standalone Python 3 + SymPy exact verification suite testing all five breakthrough modules over finite fields (`F_2`, `F_3`, `F_17`, `F_257`, `F_65537`), exact rationals (`Q`), and symbolic algebra.
- `README.md`: Overview and reproduction instructions.

## Summary of Main Theorems
1. **Theorem 3.2 (Rectangular Popov & Hermite Normal Forms Over Arbitrary Fields, Including `F_2`)**:
   - Breaks Jeannerod-Neiger-Villard (2018) (`O~(N^{1 + (5/4)*beta} d)` for Popov and `O~(N^{1 + (9/4)*beta} d)` for Hermite on `N^beta x N` matrices of degree `<= d`, arbitrary rank `r <= m`).
   - Establishes the exact canonical row Popov complexity `Theta*(N^{1 + beta + beta^2/4} d + N^{1 + beta} d sqrt(log d))` via Predictable-Degree ground-field projection, `X = 0` left-unimodular pivoting (zero field extensions even over `F_2`), fixed-order reversed-column recursive `LUQ` pivot extraction, and zero-error polynomial certification, matched by a zero-gate unimodular block-gadget lower bound.
   - Establishes rectangular Hermite complexity `O~_eps(N^{omega_F(1, 2*beta, beta) + eps} d)` (`n - m = Theta(N)`), matching the upper-bidiagonal unimodular staircase output-size lower bound `Omega(N^{1 + 2*beta} d)` for explicit coefficient output throughout `0 < beta <= 1/2`.
2. **Theorem 4.1 & Corollary 4.2 (Universal Two-Phase Law for Rectangular Minimal Kernel & Approximant Bases)**:
   - Phase I (`0 < eta <= 1`): Fixed-order scalar row compression + zero-postprocessing active-row Popov interleaving achieves `O_{F,eps}(N^{1 + eta + eta^2/4 + eps})`, breaking Zhou-Labahn-Storjohann (ISSAC 2012) (`O~(N^{9/4})`) on exact minimal polynomial nullspace/syzygy bases and Kronecker matrix pencils as well as Jeannerod-Neiger-Schost-Villard (2017) (`O(N^{1 + (5/4)*eta})`) on minimal approximant bases, with a matching zero-gate lower bound.
   - Phase II (`eta >= 1`): Proves `Theta*(m^{5/4} k sigma + m k sigma sqrt(log(2 + k*sigma/m)))` (and `Theta*(m^{5/4} n d + m n d sqrt(log(2 + n*d/m)))` for exact untruncated syzygy bases) even at single-column `k = 1` (`n = 1`) via a zero-gate strided Kronecker monomial-carrier gadget.
3. **Theorem 5.1 (Dimensional Jump & Irrational Global Saddle for Multivariate Power-Series Composition & Frobenius Reversion)**:
   - Shows a strict dimensional jump from univariate `N^{3/2}` (`k = 1`) to `k >= 2` while breaking 1-stage `k`-D Brent-Kung (`N^{25/16} = N^{1.5625}`), achieving the dimension-universal irrational minimax saddle `E* = (5 + 4*sqrt(2))/7 ~= 1.52240775` at `alpha* = beta* = (9 - 4*sqrt(2))/7 ~= 0.47759225` for all formal local diffeomorphisms (`det J_G(0) != 0`) and formal system reversion.
   - In fixed positive characteristic `p > 0` (including `p = 2`), achieves division-free `O_{p,k}(N (log N)^{3/2} exp(O((log log log N)^2)))` circuits for composition and tangent-to-identity formal system reversion, matched by characteristic-free `Omega_{p,k}(N sqrt(log N))` division-free lower bounds.
4. **Theorem 6.1 (Unbalanced Rectangular Cauchy-Like Operators — Resolving Open Problem 147.B)**:
   - Proves hybrid dense-rectangular vs. structured bounds `min(omega_R(1, beta, alpha), 1 + (5/4)*alpha)` for batched application `A B` and `min(1 + beta + beta^2/4, 1 + (5/4)*alpha)` for all-rank Moore-Penrose pseudoinverse action/pairing `A^+ F`, strictly improving Study 147 across `alpha <= beta < sqrt(4 + 5*alpha) - 2`, backed by unbalanced rectangular collision degeneration and a global constant-rank real-analytic `C^3` Moore-Penrose `[uvw]`-jet lower bound with zero gap on both boundaries `beta = alpha` and `beta = 1`.
5. **Theorems 7.1 & 7.2 (Commutative-Ring Cayley-Hamilton Matrix Power Series & Arbitrary-Field Singular Sylvester/Stein Solvers)**:
   - Evaluates `f(G(X)) mod X^d` in `M_n(K)[X]/(X^d)` (`n = floor(d^theta)`, arbitrary `G(0)`) completely division-free over every field `K` (including `F_2`) in exponent `max(2, (11/4)*theta + 1)`, beating `frontier` Study 266 across `theta in (2/9, 1)` (saving up to `d^{7/22}` at `theta = 4/11`).
   - Solves arbitrary-field singular consistent/inconsistent Sylvester (`A X - X B = C`) and Stein (`X - A X B = C`) equations deterministically in `O~_eps(n^{9/4 + eps})` via Frobenius rational canonical decomposition and an `O(d e)` bivariate Bezout-Horner difference-quotient solver with explicit dual inconsistency certificates.

## Reproduction Commands
```bash
python3 verify_polynomial_matrix_multivariate_sylvester.py
pdflatex polynomial_matrix_multivariate_sylvester_complexity.tex
pdflatex polynomial_matrix_multivariate_sylvester_complexity.tex
```

### Output models and field choices

The unweighted staircase repeats input coefficients, so its lower bound counts writes. With independent superdiagonal weights, $\binom m2(n-m)d$ distinct products must appear at scalar gates of any straight-line circuit returning the coefficients on that family. Module 1 tests both variants, including the weighted identity over two prime fields. Popov right division uses row reversal over the ground field. The Hermite pivot search can use an extension of logarithmic degree over small finite fields. See the [shared corrections record](../../../README.md#corrections-for-studies-361363).

# Sub-Brent–Kung Power-Series Composition, Frobenius Circuits, and Polynomial Matrix Complexity in the $\Sigma_{9/4}$–$\sqrt{\log n}$ Regime

This archive contains the complete manuscript, compiled PDF monograph, and standalone executable verification suite establishing new asymptotic upper and lower bounds for formal power-series composition, compositional inversion (reversion), positive-characteristic Frobenius circuits, noncommutative matrix power series, and arbitrary-field polynomial matrix multiplication, inversion, and determinant computation.

## Archive Contents

- `power_series_polynomial_matrix_complexity.tex` — Self-contained LaTeX source (30 pages, portable across `pdflatex` and `lualatex`, using only standard TeX Live packages).
- `power_series_polynomial_matrix_complexity.pdf` — Compiled publication-ready PDF monograph.
- `verify_power_series_poly_matrix.py` — Standalone Python 3 verification suite (no external dependencies beyond the Python 3 standard library) testing all eight mathematical components of the paper across exact rational arithmetic and finite fields $\mathbb{F}_2, \mathbb{F}_3, \mathbb{F}_5, \mathbb{F}_{17}, \mathbb{F}_{64}, \mathbb{F}_{257}, \mathbb{F}_{65537}$.
- `README.md` — Package overview, dependency ledger, build instructions, and verification commands.

## Imported Foundations Ledger

The paper maintains an explicit separation between unconditional algebraic reductions proved from first principles and three imported foundations from the reference repositories:

1. **(H1) Exact Matrix Multiplication Exponents (`openai/math` Family 379.6, `OAI.LinearAlgebra.SpectralBooks`, commit `d8a83e95f278`):** Over every field $F$, $\omega_F = 9/4$, $\alpha_F = 1/2$, rectangular exponent $\omega_F(x,y,z) = x + y + [\max(0, (x+y)z - xy)]^2/(4xyz)$ for $x \ge y \ge z > 0$, $\underline{R}_{\overline{F}}(T_n) \ge n^{9/4}$, and $\ge \lceil n^{9/4}/2\rceil$ nonscalar multiplication/division gates.
2. **(H2) Single-Layer Bilinear Polynomial Multiplication (`frontier/complexity-theory` Study 06 `fourier_depth`, Theorem 1.1(2), commit `4ef00d6aa4cf`):** Over every field $K$, formal multiplication in $K[X]_{<d}$ admits fan-in/out-$\le 2$ bilinear circuits of depth $O(\log d)$ and size $O(d \sqrt{\log d} \exp(O((\log\log\log d)^2)))$ with a single bilinear product layer of width $R(d) \le d(2 + \log\log d)^{O(1)}$.
3. **(H3) Batched Abelian DFT & Convolution Lower Bounds (`openai/math` Family 379.4, `batchedFourierComplexity`, and `frontier/complexity-theory` Study 08):** $\Omega(J m \sqrt{\log m})$ binary linear gates for $J$ independent order-$m$ cyclic DFTs and $\Omega(m\sqrt{\log m})$ division-free gates for formal polynomial multiplication.

## Reproducing the PDF and Running the Verification Suite

To run the full verification suite:

```bash
python3 verify_power_series_poly_matrix.py
```

To recompile the manuscript from source:

```bash
pdflatex -interaction=nonstopmode -halt-on-error power_series_polynomial_matrix_complexity.tex
pdflatex -interaction=nonstopmode -halt-on-error power_series_polynomial_matrix_complexity.tex
```

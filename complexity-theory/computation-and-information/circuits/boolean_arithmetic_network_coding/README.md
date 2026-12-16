# Boolean arithmetic circuits and undirected network coding

[Topic](../README.md) · [Paper](boolean_arithmetic_network_coding.pdf) · [LaTeX source](boolean_arithmetic_network_coding.tex) · [Overview](../../../complexity-overview.pdf)

Theorem 1.1 gives the size and depth of explicit degree-three Boolean circuits. Theorem 1.2(1) treats division and integer square root with a joint precision estimate. Part (2) uses the nonuniform [arithmetic product theorem](../../../algebra-and-transforms/fourier-algorithms/fourier_depth/README.md) for polynomial multiplication over finite fields. Theorems 1.3–1.5 concern routing, conditional Boolean lower bounds and reconfigurable shifts.

See the [source modules](src/README.md), [tests](tests/README.md) and [finite results](results/README.md).

## Package Contents

- `boolean_arithmetic_network_coding.tex` — Self-contained LaTeX source of the paper (compatible with both `pdflatex` and `lualatex`).
- `boolean_arithmetic_network_coding.pdf` — Compiled PDF of the paper.
- `src/boolean_circuits.py` — Explicit DAG Boolean circuit representation, subcubic ($\Delta \le 3$) fan-out tree compiler (Lemma 2.1), Brent–Kung parallel-prefix carry-lookahead adder, $\mathbb{F}_2[T]$ cyclic-convolution circuit builder, and dyadic $\mathbb{Z}[1/2]$ spectral-repair count-interpolation verifier.
- `src/undirected_network_coding.py` — Subcubic pure-$\{\mathrm{COPY}, \mathrm{XOR}\}$ $1$-shot $\mathbb{F}_2$-linear undirected network coding extractor (Lemma 4.1), BFS ball-growth distance analyzer (Lemma 4.2), and exact HiGHS linear-programming multicommodity-flow rate solver.
- `src/zero_gate_reductions.py` — Exact bit-window verifiers for all zero-gate shift embeddings (Lemma 5.4: quotient, remainder, squaring, fixed-window floor square root $A_\ell(X) = U_\ell^2 + X\cdot 2^{x_{\mathrm{lo}}} + U_\ell$, and 2D zero-wraparound finite-field $\mathbb{F}_{p^n}$ shift $B(T) = 2^{\ell_1}T^{\ell_2}$).
- `tests/run_all_verifications.py` — Master verification suite running all unit and invariant checks and generating `results/verification_report.json`.
- `results/verification_report.json` — Recorded machine-verified metrics corresponding to Tables 2 and 3 of the paper.

## Rebuilding and Running Verifications

```bash
# Run the complete Python verification suite
python3 tests/run_all_verifications.py

# Compile the LaTeX manuscript (either pdflatex or lualatex)
pdflatex -interaction=nonstopmode -halt-on-error boolean_arithmetic_network_coding.tex
pdflatex -interaction=nonstopmode -halt-on-error boolean_arithmetic_network_coding.tex
```

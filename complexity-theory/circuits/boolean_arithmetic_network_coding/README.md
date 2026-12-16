# Boolean Arithmetic Circuits and the Refutation of the Undirected Network Coding Conjecture

Research package containing the formal LaTeX paper, compiled PDF, and executable Python circuit-compilation and verification suite establishing:

1. **Theorem 1.1 (Shallow Sub-$n\log n$ Subcubic Boolean Circuits for Integer Multiplication, Squaring, and Shifting):**
   Explicit quasilinear-time uniform, subcubic ($\Delta \le 3$, fan-in $\le 2$, fan-out $\le 2$) Boolean circuits over $\{\wedge, \vee, \neg\}$ of size $O_\varepsilon(n(1+\log_2 n)^{1/2+\varepsilon})$ and parallel depth $O_\varepsilon((1+\log_2 n)^{1+\varepsilon})$, plus a single $\mathsf{P}$-uniform family achieving size $n(\log_2 n)^{1/2+o(1)}$ and depth $(\log_2 n)^{1+o(1)}$ simultaneously.
2. **Theorem 1.2 (Exact Division, Floor Square Root, and Universal Finite-Field $\mathbb{F}_{p^n}$ Circuits):**
   Subcubic Boolean circuits of size $O_\varepsilon(n(1+\log_2 n)^{1/2+\varepsilon})$ and depth $O_\varepsilon((1+\log_2 n)^{2+\varepsilon})$ for exact integer quotient, remainder, and floor square root, and size $O_\varepsilon(N(1+\log_2 N)^{1/2+\varepsilon})$, depth $O_\varepsilon((1+\log_2 N)^{1+\varepsilon})$ uniformly across all primes $p \ge 2$ and extension degrees $n \ge 1$ ($N = n\lceil\log_2 p\rceil$) for multiplication in $\mathbb{F}_p[T]$ and $\mathbb{F}_{p^n}$.
3. **Theorem 1.3 (Disproof of the Li–Li 2004 Undirected $k$-Pairs Network Coding Conjecture):**
   Explicit subcubic ($\Delta \le 3$) unit-capacity undirected $k$-unicast networks $G_k$ on $O_\varepsilon(k(\log_2 k)^{1/2+\varepsilon})$ vertices with $1$-shot zero-error scalar $\mathbb{F}_2$-linear coding rate $\ge 1$ and multicommodity flow rate $\mathrm{MCF}(G_k) = O_\varepsilon((\log_2 k)^{-1/2+\varepsilon})$, yielding an unbounded coding-to-flow gap $\Omega_\varepsilon((\log_2 |V_k|)^{1/2-\varepsilon})$ and forcing $K_r$ minors and treewidth $\Omega_\varepsilon((\log_2 k)^{1/4-\varepsilon/2})$.
4. **Theorem 1.4 (Matching Nonuniform and Average-Case $B_2$-Circuit Lower Bounds under Variable-Count Weak ETH):**
   Matching $\Omega(n\sqrt{\log n})$ (resp. $\Omega(N\sqrt{\log N})$) nonuniform unbounded-fan-out $B_2$-circuit lower bounds across all eight arithmetic and shifting primitives, persisting on average-case circuits succeeding on a $2^{-\rho n}$ fraction of primary inputs ($0 \le \rho < 1 - 1/\sqrt{2}$).
5. **Theorem 1.5 (Reconfigurable Shift Capacity Law and Model Dichotomy):**
   Sharp $\Theta_D(k\log k)$ vs. $\Theta_D^*(k\sqrt{\log k})$ capacity separation between multicommodity routing and undirected network coding on cyclic-shift reconfigurable networks, contrasted with the $0$-gate vs. $\Theta^*(n\sqrt{\log n})$-step model separation for $N\times N$ matrix transposition.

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

# Total Search, Nash Equilibria, and Separation-Oracle Optimization After ETH and Strongly Polynomial Linear Programming

This archive contains the complete LaTeX manuscript, compiled PDF, runnable Python 3 verification suite, and recorded verification report for the paper:

> **Total Search, Nash Equilibria, and Separation-Oracle Optimization After ETH and Strongly Polynomial Linear Programming**

## Summary of Main Results

1. **Theorem 1.1 (Subexponential Collapse of White-Box $\mathsf{TFNP}$ and the Global-Threshold $\mathsf{PLS}$ Bypass)**:
   Relative to the uniform deterministic `#k-SAT` theorem of `anthropics/formal-math` (`AF-E01`, `eth/Solution.lean`), we construct deterministic $2^{O(G/\sqrt{\log G})}$-time exact solution counters and lexicographic witness extractors for bounded-fan-in Boolean circuits of size $G \ge n$ specifying `End-of-Line` ($\mathsf{PPAD}$), `Leaf` ($\mathsf{PPA}$), `Sink-of-Line` ($\mathsf{PPADS}$), and `Pigeonhole-Circuit` ($\mathsf{PPP}$). On linear-size circuits $G = O(n)$, this refutes linear-circuit $\mathsf{PPAD}$-$\mathsf{ETH}$ and achieves $2^{O(n/\sqrt{\log n})}$ deterministic collision finding, asymptotically beating both the $\Theta(2^{n/2})$ classical randomized birthday bound and the $\Theta(2^{n/3})$ quantum black-box collision bound. For $\mathsf{PLS}$ and $\mathsf{CLS} = \mathsf{PPAD} \cap \mathsf{PLS}$, a global-threshold binary-search bypass avoids the $\Omega(nG)$ multi-neighbor `Circuit-Flip` blowup and achieves deterministic time $(m+n)2^{O((G+m)/\sqrt{\log(G+m)})}$.

2. **Theorem 1.2 (Three-Regime Post-ETH Splitting of Nash Equilibrium Complexity)**:
   - **(a) Sparse Multi-Player Equilibria**: Support-preserving simplex-grid quantization ($K = \lceil \Delta s / \varepsilon \rceil$) compiles $N$-player Polymatrix and Graphical $\varepsilon$-Well-Supported Nash Equilibria ($\varepsilon$-WSNE) into sparse Boolean circuits solved deterministically in $2^{O((|E|s^2 + Ns)\log^2(\Delta s/\varepsilon)/\sqrt{\log N})} = 2^{o(N)}$ time, refuting Conjecture 2.1 of Golowich (2026) and the BPR exponential polymatrix hypothesis.
   - **(b) Dense $N \times N$ Bimatrix $\varepsilon^*$-Nash**: A self-contained reduction from `OpenAI 136.1` quasilinear $(\varepsilon_0, \delta_0)$-`GCircuit` via 9 binary-action polymatrix gate gadgets, monotone weak-Boolean conversion and bounded-slack fan-out pruning, greedy unit-edge conflict-graph block coloring ($|E(S_a, T_b)| \le 1$), and Rademacher-uniformized bimatrix embedding establishes $N^{(\log N)^{1-o(1)}}$ hardness of constant-$\varepsilon^*$ Bimatrix Nash under Weak $\mathsf{PPAD}$-ETH with no unproved PCP premise.
   - **(c) Dense $N \times N$ Bimatrix Equilibrium Selection**: An $O(n^2)$-time $(8n^2,4n^2)/(2n^2,10n^2)$ Clause-Audit and Floor-Audit Bimatrix Reduction maps arbitrary unrestricted-width $n$-variable, $O(n)$-clause CNFs into $(2n + M + 2) \times (2n + M + 2)$ integer bimatrix games (where $(\perp,\perp)$ is the unique Nash equilibrium whenever $\Phi$ is unsatisfiable), proving $2^{\Omega(N)}$ survival of Maximum-Welfare, Second, and Support-Avoidance Nash Equilibrium under Unrestricted-Width Linear-CNF ETH (`CNF-ETH`).

3. **Theorem 1.3 (Strategically Zero-Sum & Socially-Concave Rosen Polymatrix Games Over $\mathbb{R}$)**:
   Using double-centering projectors $J_{s_i} W_{ij} J_{s_j}$ and a shift-annihilating canonical decomposition, we give an $O(\sum_{\{i,j\}\in E} s_i s_j)$ exact real-arithmetic recognition and multiplier-recovery algorithm for strategic equivalence to global zero-sum polymatrix games (with explicit local-minor and cycle-gain obstruction witnesses), and compile exact Nash and coupled-constraint ($Ax \le b$) Rosen quadratic variational equilibria into `OpenAI 380.1` (`thm:lp` and `thm:lcp`) in deterministic strongly polynomial time over $\mathbb{R}$.

4. **Theorem 1.4 (The Separation-Oracle Optimization Dichotomy)**:
   Addressing the separation-oracle question in `OpenAI 380.1` (`closing.tex`):
   - **(a)** For every $n \ge 3$, an adaptive antipodal slab-slicing adversary on non-duplicate $\{-1,+1\}^n$ normals ($\Delta(A) \le n^{n/2}$, $b_\sigma + b_{-\sigma} > 0$) forces at least $2^{n-1}$ deterministic (and $(1 - 2\delta)2^{n-1}$ randomized) exact double-facet separation queries.
   - **(b)** Whenever an implicit polyhedron $P \subseteq \mathbb{R}^n$ of facet complexity $\le \varphi$ (even with $2^{\Omega(n)}$ extension complexity, e.g., Edmond's non-bipartite matching polytope) is coupled with short rational side normals $C \in \mathbb{Q}^{m \times n}$ (bit-length $\le \psi$) and arbitrary real capacities $d \in \mathbb{R}^m$ and objective $c \in \mathbb{R}^n$, Hadamard bordered-determinant linear-type invariance + GLS basis extraction + `OpenAI 380.1` (`thm:lp`) solves $\max\{c^\top x : x \in P,\, Cx \le d\}$ exactly over $\mathbb{R}$ in deterministic strongly polynomial time $\mathrm{poly}(n, m, \varphi, \psi)$.

## Directory Layout

- `tfnp_equilibria_oracle_lp.tex` — Self-contained LaTeX source (`pdflatex` and `lualatex` compatible).
- `tfnp_equilibria_oracle_lp.pdf` — Compiled publication-grade PDF manuscript.
- `src/tfnp_solvers.py` — White-box TFNP to duplicate-free `#3-SAT` compilers and solvers (`End-of-Line`, `Pigeonhole-Circuit`, `PLS` Global-Threshold Bypass).
- `src/nash_reductions.py` — Support-preserving simplex WSNE quantizer, all 9 `GCircuit` polymatrix gate gadgets, greedy $|E(S_a,T_b)| \le 1$ block partitioner, and Wide-CNF Clause-Audit Bimatrix Reduction + HiGHS MILP global Nash verifier.
- `src/polymatrix_rosen.py` — Exact `Fraction` double-centering strategic zero-sum recognizer, shift-annihilating canonical rescaler, and coupled Rosen Variational Equilibrium solver.
- `src/oracle_lp_dichotomy.py` — Adaptive $2^{n-1}$-query antipodal slab adversary and Frank–Tardos + exact rational simplex basis recovery on Edmond's non-bipartite blossom matching polytope with $10^{-16}$-scale budgets.
- `tests/run_all_verifications.py` — Master verification script reproducing all checks.
- `results/verification_report.json` — Recorded machine-checked verification output.

## Reproducing Verifications and PDF Compilation

```bash
python3 tests/run_all_verifications.py
pdflatex -interaction=nonstopmode -halt-on-error tfnp_equilibria_oracle_lp.tex
pdflatex -interaction=nonstopmode -halt-on-error tfnp_equilibria_oracle_lp.tex
```

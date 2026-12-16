# Total search, Nash equilibria and oracle optimization

[Topic](../README.md) · [Paper](tfnp_equilibria_oracle_lp.pdf) · [LaTeX source](tfnp_equilibria_oracle_lp.tex) · [Overview](../../../complexity-overview.pdf)

Theorem 1.1 uses exact counts under prefix restrictions for total search. For the clause-audit games in Theorem 1.2, the equilibrium count is one plus twice the satisfying assignment count. Use Proposition 2.5 for the reduction at linear clause density. The [selector and game tests](test_clause_audit.py) exercise this argument on finite instances.

Theorem 1.4 distinguishes hidden slabs from optimization over a fixed integral row family. The latter needs a known coefficient bound and a violated-row oracle on rational queries. A generic separating hyperplane does not supply this interface. The oracle script illustrates a matching instance. It does not implement the general sign compression or LP algorithm.

[Modules](src/README.md) · [Tests](tests/README.md) · [Recorded checks](results/README.md)

## Directory Layout

- `tfnp_equilibria_oracle_lp.tex` — Self-contained LaTeX source (`pdflatex` and `lualatex` compatible).
- `tfnp_equilibria_oracle_lp.pdf` — Compiled PDF manuscript.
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

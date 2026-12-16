# Automata, logarithmic space and polynomial identity testing

[Topic](../README.md) · [Paper](automata_logspace_nc_pit.pdf) · [LaTeX source](automata_logspace_nc_pit.tex) · [Overview](../../../complexity-overview.pdf)

The binary encoding in Lemma 3.3 preserves membership in both directions. Theorem 1.2(3) assumes a supplied polynomial clock, fixed rational probabilities and error at most one third. The later sections distinguish deterministic approximation of Laplacian systems from polynomial identity testing.

[Modules](src/README.md) · [Tests](tests/README.md) · [Recorded checks](results/README.md)

## Directory Layout

- `automata_logspace_nc_pit.tex` — Self-contained LaTeX manuscript (`pdflatex` and `lualatex` compatible).
- `automata_logspace_nc_pit.pdf` — Compiled PDF manuscript.
- `src/two_way_automata.py` — Binary $2\mathsf{NFA}$/$1\mathsf{NFA}$ builders, Block-Boundary Automaton Contraction compiler, and exact rational Markov solver for the $(h+5)$-state Coin-Clock $2\mathsf{PFA}$.
- `src/logspace_laplacian_roabp.py` — Lazy-walk Green's-operator Laplacian solver for undirected and asymmetric Eulerian digraphs, plus deterministic width-$w$ ROABP equivalence & witness search.
- `src/nc_modular_pit.py` — Exact `Fraction` and small-prime modular hitting tuples $\mathbf{T}_{n,s} \bmod p$, universal denominator $\Lambda_{n,d}$ verifier, and $O(d)$-vector noncommutative formula evaluator (tested on Amitsur–Levitzki $S_4$ and Jacobi identities).
- `tests/run_all_verifications.py` — Master test runner reproducing all finite verifications.
- `results/verification_report.json` — Recorded machine-verified test report.

## Reproducing Verifications and PDF Compilation

```bash
python3 tests/run_all_verifications.py
pdflatex -interaction=nonstopmode -halt-on-error automata_logspace_nc_pit.tex
pdflatex -interaction=nonstopmode -halt-on-error automata_logspace_nc_pit.tex
```

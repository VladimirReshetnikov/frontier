# SAT, Max-SAT and circuit counting

[Library](../../README.md) › [Complexity theory and algorithms](../README.md) · [Archive registry](../../REGISTRY.md)

Find algorithms for Boolean satisfiability and counting assignments here. Follow the cycle papers for sparse incidence graphs, the per-literal work for unrestricted clause width, and the last two papers for related constraints.

**Application to games.** The linear-density case of Corollary 1.3 in [the shallow circuit paper](layer_count/layer_count.pdf) is relevant to the [correction on equilibrium selection](../models-and-reductions/tfnp_equilibria_oracle_lp/CORRECTION.md). The correction also derives the needed bound directly from two counts of 3-CNF assignments.

**Reading order.** The four December 14 SAT archives arrived within six minutes. Compare cyclic cores with cycle surplus for incidence graphs. The per-literal and parity-test papers take different approaches to the bounds.

The tables below follow the subject matter. ZIP modification times are in Pacific time. See the [registry](../../REGISTRY.md) for exact chronological order.

## Reports

| Study and package guide | Problem | Open | ZIP modified |
| --- | --- | --- | --- |
| [Subexponential SAT with local parity tests](subexponential_sat/README.md) | Combines parity tests and quadratic estimates to study explicit counting bounds, sparse incidence graphs, and the cost of crossings. | [PDF](subexponential_sat/subexponential_sat.pdf) · [TeX](subexponential_sat/subexponential_sat.tex) | 2026-12-14 17:01:13 |
| [Cycle surplus and digit lifting in SAT](subexponential_sat_cycles/README.md) | Studies how the cycle surplus of a 3-CNF incidence graph controls solving time and how digit polynomials restore exact counts. | [PDF](subexponential_sat_cycles/subexponential_sat_cycles.pdf) · [TeX](subexponential_sat_cycles/subexponential_sat_cycles.tex) | 2026-12-14 16:57:28 |
| [SAT counting by cyclic core compression](sat_cyclic_core/README.md) | Combines bridge deletion in incidence graphs with arbitrary-precision tensor contraction to study polynomial-space counting bounds in terms of cycle rank. | [PDF](sat_cyclic_core/paper.pdf) · [TeX](sat_cyclic_core/paper.tex) | 2026-12-14 16:55:55 |
| [Subexponential SAT bounds per literal](subexponential_sat_progress/README.md) | Compares cached and polynomial-space tensor contraction algorithms for counting arbitrary-width CNF solutions and examines their cost per variable occurrence. | [PDF](subexponential_sat_progress/subexponential_sat_progress.pdf) · [TeX](subexponential_sat_progress/subexponential_sat_progress.tex) | 2026-12-14 16:56:46 |
| [Counting solutions of shallow circuits](layer_count/README.md) | Reduces exact counting for unbounded fan-in AND and OR circuits and arbitrary-width CNF formulas to Boolean tensor contraction. | [PDF](layer_count/layer_count.pdf) · [TeX](layer_count/layer_count.tex) | 2026-12-13 16:16:43 |
| [Hitting Set and sparse Max-SAT outputs](sparse_outputs/README.md) | Studies deterministic algorithms for bounded-rank Hitting Set and counting assignments that violate few constraints in bounded-width Max-SAT. | [PDF](sparse_outputs/sparse_outputs.pdf) · [TeX](sparse_outputs/sparse_outputs.tex) | 2026-12-13 14:55:23 |

## Related topics

[Projected counting and sampling](../projected-counting/README.md) · [Graph algorithms and exact counting](../graph-algorithms/README.md) · [Algorithms for ordinal arithmetic](../ordinal-arithmetic/README.md)
